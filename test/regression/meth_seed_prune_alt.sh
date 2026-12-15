#!/usr/bin/env bash
# test/regression/meth_seed_prune_alt.sh
#
# Regression for the --meth seed prune's ALT realign (reported in
# fg-labs/bwa-mem3#908, item 31).
#
# The prune (--meth-seed-prune, spec30 by default under --meth) keeps a read's
# longest seed and drops the short repetitive ones. A read from an ALT copy
# matches that copy exactly, so its longest seed is the ALT one, while the seeds
# it shares with the primary assembly can all be short: pruned, the read never
# finds its primary-assembly hit. So on an index with a .alt, a read whose pruned
# alignment is left with a live ALT region (one no primary-assembly region of
# equal or higher score overlaps) is aligned again without the prune, with its
# mate under paired-end. The single-pair case, with -j and --alt-project, is at
# the end of meth_alt_project.sh; this script pins the rule on a simulation:
#
#  1. Membership. With the insert size pinned (-I), each template's records
#     equal either --meth-seed-prune=off's or the bare prune's
#     (BWAMEM3_METH_PRUNE_ALT_REALIGN=0). All three classes must be populated:
#     templates only the realign explains (equal to off, not to the bare prune),
#     templates still pruned (equal to the bare prune, not to off), and the rest.
#     Paired-end and single-end, for spec30 and baseline.
#  2. The invariant: no primary record of the default output is on an ALT contig
#     when off places that template's primary record on the primary assembly.
#  3. The statistics line counts the fired and realigned reads, realigns a mate
#     with the read that fired (paired-end realigns more reads than fired, an
#     even number), and counts none with the realign off or without a .alt.
#     BWAMEM3_METH_PRUNE_ALT_REALIGN=off is the bare prune, as =0 is, and an
#     unknown value warns and leaves the realign on.
#  4. -t 1 equals -t 4.
#  5. --dedup-reads on equals off, with duplicate pairs among the realigned ones,
#     and BWAMEM3_DEDUP_READS_VERIFY=1 agrees.
#  6. -j: the realign still fires (the .alt marks are read before -j clears
#     them), and membership holds against the -j references.
#  7. Without a .alt nothing is realigned: the default equals the run with the
#     realign off and counts no fired read. Both runs take the same code path,
#     so this does not show that the pruned path itself is unchanged; that is
#     the BWA_MEM3_BASE comparison, which CI does not run (it has no base
#     binary), so it is a manual check.
#  8. The realign's chunked path: extension rounds with more picked reads than
#     BATCH_SIZE (1024 on arm64, 512 elsewhere), so they are realigned in
#     several kernel calls (alt_split_rounds counts them), give the records of
#     the same input aligned one block at a time, where no round splits. The
#     input is the ALT reads written six times (5,760 reads), aligned with
#     --dedup-reads off; BWA3_XBATCH_EXT=8 and BWA3_EXT_ROUND_SEEDS=0 make each
#     work item (a quarter of 8 blocks here, as the item layout's tail) one
#     round.
#  9. pestat --meth realigns as mem --meth does: over every pair (-s 1) its
#     estimate equals one mem --meth batch's, which here differs from the bare
#     prune's (the realign changes the pairs the estimator sees).
#
# The reference is one 120 kb primary contig and four ALT contigs, each a copy
# of 3 kb of it. Two differ from it every 16 to 22 bases, so a read from them
# shares no seed of 25 bases with the primary contig; one differs every 50; and
# one is identical over its first half and differs every 16 to 22 after. The
# primary contig also holds four 400 bp repeats, each copied twice elsewhere on
# it with a difference every 16 to 22 bases, so the bare prune changes records
# away from the ALT contigs too. Reads are bisulfite-converted 150 bp pairs with
# 0.3% errors, from the ALT contigs, the regions they copy, the repeats and the
# rest; one pair in ten is written twice.
#
# Inputs:
#   BWA_MEM3      -- the binary under test (default: this repository's bwa-mem3)
#   BWA_MEM3_BASE -- optional: the base commit's binary, for (7); not set in CI
#   TMPDIR        -- optional scratch parent; only the owned child is removed,
#                    and only on success
# python3 (3.9 or newer) is required.
set -euo pipefail
set -E

fail() {
    echo "FAIL: meth_seed_prune_alt: $*" >&2
    exit 1
}
unset BWAMEM3_METH_SEED_PRUNE BWAMEM3_METH_PRUNE_ALT_REALIGN BWAMEM3_DEDUP_READS CDPATH
unset BWA3_XBATCH_EXT BWA3_EXT_ROUND_SEEDS
unset BWAMEM3_METH_PRUNE_T BWAMEM3_METH_PRUNE_L BWAMEM3_METH_PRUNE_U BWAMEM3_METH_PRUNE_KB
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
abspath() {
    case "$1" in
        /*) printf '%s\n' "$1" ;;
        */*) printf '%s\n' "$PWD/$1" ;;
        *) command -v "$1" || printf '%s\n' "$1" ;;
    esac
}
BIN=$(abspath "${BWA_MEM3:-$here/../../bwa-mem3}")
[[ -x $BIN ]] || fail "BWA_MEM3 ($BIN) is not executable"
BASE_BIN=""
if [[ -n ${BWA_MEM3_BASE:-} ]]; then
    BASE_BIN=$(abspath "$BWA_MEM3_BASE")
    [[ -x $BASE_BIN ]] || fail "BWA_MEM3_BASE ($BASE_BIN) is not executable"
fi
command -v python3 > /dev/null 2>&1 || fail "python3 not on PATH"
python3 -I -c 'import sys; sys.exit(sys.version_info < (3, 9))' \
    || fail "python3 3.9 or newer is required ($(python3 -I -V 2>&1))"
parent=${TMPDIR:-/tmp}
[[ -d $parent ]] || fail "scratch parent does not exist: $parent"
[[ $parent = /* ]] || parent=./$parent
parent=$(cd -- "$parent" && pwd) || fail "cannot resolve the scratch parent: $parent"
WORK=$(mktemp -d "$parent/meth-seed-prune-alt.XXXXXX") || fail "cannot create a scratch directory under $parent"
cleanup() {
    local status=$?
    if [[ $status -eq 0 ]]; then
        rm -rf "$WORK"
    else
        echo "meth_seed_prune_alt: artifacts retained at $WORK" >&2
    fi
}
trap cleanup EXIT
trap 'fail "line $LINENO: $BASH_COMMAND (artifacts: $WORK)"' ERR
cd "$WORK"

python3 -I - << 'PY'
import random
from pathlib import Path

rng = random.Random(96231)
COMP = str.maketrans("ACGT", "TGCA")


def dna(n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def diverge(seq: str, lo: int, hi: int) -> str:
    """A copy of seq with a transversion every lo..hi bases (seen under either conversion)."""
    out = list(seq)
    p = rng.randint(lo, hi) // 2
    while p < len(out):
        out[p] = out[p].translate(COMP)
        p += rng.randint(lo, hi)
    return "".join(out)


chr1 = list(dna(120_000))
# Four 400 bp repeats, each with two diverged copies elsewhere on chr1.
repeats = []
for k in range(4):
    src = 60_000 + 6_000 * k
    unit = "".join(chr1[src : src + 400])
    for c in range(2):
        dst = src + 2_000 * (c + 1)
        chr1[dst : dst + 400] = diverge(unit, 16, 22)
    repeats.append(src)
chr1 = "".join(chr1)
# ALT contigs: copies of 3 kb of chr1. Dense ones lose every 25-base seed.
alts = {}
alt_src = {}
for k, (lo, hi) in enumerate([(16, 22), (16, 22), (50, 50), (16, 22)]):
    start = 5_000 + 10_000 * k
    name = f"chr1_alt{k + 1}"
    alts[name] = diverge(chr1[start : start + 3_000], lo, hi)
    alt_src[name] = start
# The last one is identical to chr1 over its first half: a read there has an
# equal primary-assembly hit, so a pair across the join has one end that fires.
alts[name] = chr1[start : start + 1_500] + alts[name][1_500:]

for d in ("alt", "noalt"):
    Path(d).mkdir()
    with open(f"{d}/ref.fa", "w") as fh:
        fh.write(f">chr1\n{chr1}\n")
        for name, seq in alts.items():
            fh.write(f">{name}\n{seq}\n")
# Unlifted: the .alt names the contigs and nothing else.
Path("alt/ref.fa.alt").write_text("".join(f"{n}\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n" for n in alts))
Path("alt/alt_names.txt").write_text("".join(f"{n}\n" for n in alts))


def convert(s: str) -> str:
    out = []
    for i, c in enumerate(s):
        if c == "C":
            cpg = i + 1 < len(s) and s[i + 1] == "G"
            out.append("C" if cpg and rng.random() < 0.7 else "T")
        else:
            out.append(c)
    return "".join(out)


def errors(s: str) -> str:
    return "".join(rng.choice("ACGT") if rng.random() < 0.003 else c for c in s)


def pair(seq: str, name: str):
    length = rng.randint(250, 450)
    p = rng.randrange(0, len(seq) - length)
    frag = seq[p : p + length]
    bottom = rng.random() < 0.5
    if bottom:
        frag = frag.translate(COMP)[::-1]
    frag = convert(frag)
    return (
        f"{name}:{p + 1}:{'OB' if bottom else 'OT'}",
        errors(frag[:150]),
        errors(frag.translate(COMP)[::-1][:150]),
    )


pairs = []
for name, seq in alts.items():
    pairs += [pair(seq, name) for _ in range(120)]
    start = alt_src[name]
    pairs += [pair(chr1[start - 300 : start + 3_300], f"src_{name}") for _ in range(60)]
for k, src in enumerate(repeats):
    for c in range(3):
        at = src + 2_000 * c
        pairs += [pair(chr1[at - 200 : at + 600], f"rep{k}_{c}") for _ in range(40)]
pairs += [pair(chr1, "bg") for _ in range(600)]
rng.shuffle(pairs)
qual = "I" * 150
with open("r1.fq", "w") as r1, open("r2.fq", "w") as r2:
    for i, (name, a, b) in enumerate(pairs):
        for copy in range(2 if i % 10 == 0 else 1):
            r1.write(f"@t{i}c{copy}:{name}\n{a}\n+\n{qual}\n")
            r2.write(f"@t{i}c{copy}:{name}\n{b}\n+\n{qual}\n")
# (8): the pairs from the ALT contigs, six times each under distinct names.
with open("alt6.r1.fq", "w") as r1, open("alt6.r2.fq", "w") as r2:
    for i, (name, a, b) in enumerate(pairs):
        if name.startswith("chr1_alt"):
            for copy in range(6):
                r1.write(f"@a{i}x{copy}:{name}\n{a}\n+\n{qual}\n")
                r2.write(f"@a{i}x{copy}:{name}\n{b}\n+\n{qual}\n")

# The comparisons. A template is the run of records sharing a read name.
Path("check.py").write_text(
    '''
import itertools
import sys


def templates(path):
    with open(path) as fh:
        rows = (line for line in fh if not line.startswith("@"))
        return [(name, list(g)) for name, g in itertools.groupby(rows, key=lambda l: l.split("\\t", 1)[0])]


def primary_contigs(group):
    out = []
    for line in group:
        f = line.split("\\t")
        if not int(f[1]) & 0x900:
            out.append(f[2])
    return out


def main():
    label, alt_names, got, off, raw = sys.argv[1:6]
    alt = set(open(alt_names).read().split())
    g, o, r = templates(got), templates(off), templates(raw)
    if not (len(g) == len(o) == len(r)) or not g:
        sys.exit(f"{label}: template counts differ: {len(g)} {len(o)} {len(r)}")
    only_off = only_raw = both = 0
    for (name, a), (name_o, b), (name_r, c) in zip(g, o, r):
        if not (name == name_o == name_r):
            sys.exit(f"{label}: template order differs at {name}")
        eq_off, eq_raw = a == b, a == c
        if not (eq_off or eq_raw):
            sys.exit(f"{label}: template {name} equals neither the prune-off nor the bare-prune records")
        only_off += eq_off and not eq_raw
        only_raw += eq_raw and not eq_off
        both += eq_off and eq_raw
        for mine, theirs in zip(primary_contigs(a), primary_contigs(b)):
            if mine in alt and theirs not in alt:
                sys.exit(f"{label}: template {name} has a primary record on {mine}; prune-off places it on {theirs}")
    print(f"{label}: templates={len(g)} off_only={only_off} pruned_only={only_raw} both={both}")
    if only_off == 0:
        sys.exit(f"{label}: no template is explained only by the realign")
    if "--need-pruned" in sys.argv and only_raw == 0:
        sys.exit(f"{label}: no template kept a pruned alignment that differs from prune-off")


main()
'''
)
PY

for d in alt noalt; do
    "$BIN" index --meth "$d/ref.fa" > "$d/index.log" 2>&1 || fail "index --meth $d/ref.fa"
done

# run <label> <index dir> <pe|se> [VAR=value ...] -- [mem options]
# The reads are r1.fq and r2.fq, or ${RP}r1.fq and ${RP}r2.fq when RP is set.
run() {
    local label=$1 dir=$2 layout=$3
    shift 3
    local envs=() reads=("${RP:-}r1.fq" "${RP:-}r2.fq")
    [[ $layout == pe ]] || reads=("${RP:-}r1.fq")
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    env BWAMEM3_METH_SEED_PRUNE_STATS=1 ${envs[@]+"${envs[@]}"} \
        "$BIN" mem --meth -I 350,50 "$@" "$dir/ref.fa" "${reads[@]}" > "$label.sam" 2> "$label.log" \
        || fail "$label: mem failed: $(tail -1 "$label.log")"
    grep -v '^@PG' "$label.sam" > "$label.body"
}
# stat <label> <field>: a field of the label's [meth-seed-prune-stats] line.
stat() {
    local line
    line=$(grep -F '[meth-seed-prune-stats]' "$1.log") || fail "$1: no [meth-seed-prune-stats] line"
    [[ $line =~ (^|[[:space:]])$2=([0-9]+) ]] || fail "$1: no $2 in: $line"
    printf '%s\n' "${BASH_REMATCH[2]}"
}
RAW=BWAMEM3_METH_PRUNE_ALT_REALIGN=0

# 1, 2: membership, paired-end and single-end, spec30 (the default) and baseline.
run pe alt pe -- -t 4
run pe.off alt pe -- -t 4 --meth-seed-prune=off
run pe.raw alt pe "$RAW" -- -t 4
python3 -I check.py pe alt/alt_names.txt pe.body pe.off.body pe.raw.body --need-pruned
run se alt se -- -t 4
run se.off alt se -- -t 4 --meth-seed-prune=off
run se.raw alt se "$RAW" -- -t 4
python3 -I check.py se alt/alt_names.txt se.body se.off.body se.raw.body --need-pruned
run pe.spec30 alt pe -- -t 4 --meth-seed-prune=spec30
cmp -s pe.spec30.body pe.body || fail "an explicit --meth-seed-prune=spec30 differs from the --meth default"
run pe.base alt pe -- -t 4 --meth-seed-prune=baseline
run pe.base.raw alt pe "$RAW" -- -t 4 --meth-seed-prune=baseline
python3 -I check.py pe.baseline alt/alt_names.txt pe.base.body pe.off.body pe.base.raw.body

# 3: the statistics line.
fired=$(stat pe alt_fired_reads)
realigned=$(stat pe alt_realigned_reads)
((fired > 0)) || fail "paired-end: no read fired the realign"
((realigned > fired && realigned % 2 == 0)) \
    || fail "paired-end: realigned=$realigned, want an even count above fired=$fired (a mate is realigned with its read)"
se_fired=$(stat se alt_fired_reads)
((se_fired > 0 && se_fired == $(stat se alt_realigned_reads))) \
    || fail "single-end: fired=$se_fired realigned=$(stat se alt_realigned_reads), want equal and positive"
for label in pe.raw se.raw pe.off; do
    [[ $(stat "$label" alt_fired_reads) == 0 && $(stat "$label" alt_realigned_reads) == 0 ]] \
        || fail "$label: realign counts are not zero"
done
(($(stat pe.raw kept_smem) < $(stat pe.raw total_smem))) || fail "the bare prune removed no seed"
# The off spelling BWAMEM3_METH_SEED_PRUNE takes, and an unknown value.
run pe.raw.word alt pe BWAMEM3_METH_PRUNE_ALT_REALIGN=off -- -t 4
cmp -s pe.raw.word.body pe.raw.body || fail "BWAMEM3_METH_PRUNE_ALT_REALIGN=off differs from =0"
run pe.bad alt pe BWAMEM3_METH_PRUNE_ALT_REALIGN=bogus -- -t 4
grep -Fq "ignoring BWAMEM3_METH_PRUNE_ALT_REALIGN='bogus'" pe.bad.log \
    || fail "BWAMEM3_METH_PRUNE_ALT_REALIGN=bogus did not warn"
cmp -s pe.bad.body pe.body || fail "BWAMEM3_METH_PRUNE_ALT_REALIGN=bogus did not leave the realign on"

# 4: thread count.
run pe.t1 alt pe -- -t 1
cmp -s pe.t1.body pe.body || fail "-t 1 differs from -t 4"
[[ $(stat pe.t1 alt_realigned_reads) == "$realigned" ]] || fail "-t 1 realigned a different number of reads"

# 5: --dedup-reads. A duplicate pair takes its representative's realigned regions.
run pe.dd.on alt pe BWAMEM3_DEDUP_READS_STATS=1 -- -t 4 --dedup-reads on
run pe.dd.off alt pe -- -t 4 --dedup-reads off
cmp -s pe.dd.on.body pe.dd.off.body || fail "--dedup-reads on differs from off"
cmp -s pe.dd.off.body pe.body || fail "--dedup-reads off differs from the default"
dd=$(grep -F 'dedup-reads-stats' pe.dd.on.log) || fail "--dedup-reads on: no statistics line"
if ! [[ $dd =~ dup=([0-9]+) ]] || ((BASH_REMATCH[1] == 0)); then
    fail "--dedup-reads on memoized no pair: $dd"
fi
(($(stat pe.dd.on alt_realigned_reads) < $(stat pe.dd.off alt_realigned_reads))) \
    || fail "--dedup-reads on realigned no fewer reads than off: no duplicate pair was among the realigned ones"
run pe.dd.verify alt pe BWAMEM3_DEDUP_READS_VERIFY=1 -- -t 4 --dedup-reads on
cmp -s pe.dd.verify.body pe.body || fail "BWAMEM3_DEDUP_READS_VERIFY=1 differs from the default"

# 6: -j.
run pe.j alt pe -- -t 4 -j
run pe.j.off alt pe -- -t 4 -j --meth-seed-prune=off
run pe.j.raw alt pe "$RAW" -- -t 4 -j
python3 -I check.py pe.j /dev/null pe.j.body pe.j.off.body pe.j.raw.body
[[ $(stat pe.j alt_realigned_reads) == "$realigned" ]] || fail "-j realigned a different number of reads"

# 7: no .alt. Both runs skip the realign, so this shows only that nothing is realigned.
run noalt noalt pe -- -t 4
run noalt.raw noalt pe "$RAW" -- -t 4
cmp -s noalt.body noalt.raw.body || fail "without a .alt the default differs from the run with the realign off"
[[ $(stat noalt alt_fired_reads) == 0 && $(stat noalt alt_realigned_reads) == 0 ]] \
    || fail "without a .alt the realign counts are not zero"
cmp -s noalt.body pe.raw.body && fail "the .alt does not change the bare prune's records (ALT-aware mapping is not exercised)"
note=""
if [[ -n $BASE_BIN ]]; then
    for layout in pe se; do
        reads=(r1.fq r2.fq)
        [[ $layout == pe ]] || reads=(r1.fq)
        "$BASE_BIN" mem --meth -I 350,50 -t 4 noalt/ref.fa "${reads[@]}" 2> "base.$layout.log" \
            | grep -v '^@PG' > "base.$layout.body" || fail "base binary: mem failed ($layout)"
        run "noalt.$layout" noalt "$layout" -- -t 4
        cmp -s "noalt.$layout.body" "base.$layout.body" \
            || fail "without a .alt the output differs from the base binary's ($layout)"
    done
    note="; no-.alt output equals the base binary's"
else
    echo "SKIP: meth_seed_prune_alt: BWA_MEM3_BASE unset, no-.alt identity with a base binary not checked"
fi

# 8: the realign's chunked path.
RP=alt6. run alt6.xb alt pe BWA3_XBATCH_EXT=8 BWA3_EXT_ROUND_SEEDS=0 -- -t 4 --dedup-reads off
RP=alt6. run alt6.one alt pe BWA3_XBATCH_EXT=1 -- -t 4 --dedup-reads off
xb_split=$(stat alt6.xb alt_split_rounds)
((xb_split > 0)) || fail "chunked path: no round realigned more than BATCH_SIZE reads"
[[ $(stat alt6.one alt_split_rounds) == 0 ]] || fail "chunked path: a one-block round split its realign"
[[ $(stat alt6.xb alt_realigned_reads) == "$(stat alt6.one alt_realigned_reads)" ]] \
    || fail "chunked path: the two layouts realigned a different number of reads"
cmp -s alt6.xb.body alt6.one.body || fail "chunked path: the split rounds differ from one-block rounds"

# 9: pestat --meth estimates over the pairs mem --meth aligns, realign included.
pe_lines() { { grep '\[PE\]' "$1" || [[ $? -eq 1 ]]; } | { grep -v '17 digits' || [[ $? -eq 1 ]]; } > "$1.pe"; }
"$BIN" mem --meth -v 5 -t 4 -K 100000000 alt/ref.fa r1.fq r2.fq > /dev/null 2> est.mem.log || fail "mem --meth -K 100000000 failed"
[[ $(grep -c 'Inferring insert size' est.mem.log) -eq 1 ]] || fail "mem --meth -K 100000000 did not estimate once"
env "$RAW" "$BIN" mem --meth -v 5 -t 4 -K 100000000 alt/ref.fa r1.fq r2.fq > /dev/null 2> est.raw.log || fail "bare-prune mem --meth -K 100000000 failed"
"$BIN" pestat --meth -s 1 -t 4 -o est.tsv alt/ref.fa r1.fq r2.fq 2> est.pestat.log || fail "pestat --meth failed: $(tail -1 est.pestat.log)"
for f in est.mem.log est.raw.log est.pestat.log; do pe_lines "$f"; done
[[ -s est.mem.log.pe && -s est.pestat.log.pe ]] || fail "pestat or mem printed no [PE] lines"
cmp -s est.mem.log.pe est.raw.log.pe && fail "the realign does not change mem --meth's estimate here; the pestat check would be vacuous"
cmp -s est.pestat.log.pe est.mem.log.pe || {
    diff est.pestat.log.pe est.mem.log.pe >&2 || true
    fail "pestat --meth -s 1 estimated another distribution than one mem --meth batch (the ALT realign is not applied)"
}

echo "PASS: meth_seed_prune_alt (each template equals prune-off or the bare prune, PE/SE/baseline/-j; fired=$fired realigned=$realigned; -t1==-t4; --dedup-reads on==off; no .alt: nothing realigned$note; $xb_split rounds realigned in several calls; pestat --meth estimates as one mem --meth batch)"
