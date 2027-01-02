#!/usr/bin/env bash
# test/regression/dropped_chain_mapq.sh
#
# `mem --fast` drops most of a read's candidate chains before extension, and a dropped chain may be
# the read's true locus. So an alignment's MAPQ and XS take the heaviest dropped chain for its
# runner-up, unless an extension showed that the chain aligns to another part of the read
# (mem_capped_list). This script checks both sides on a seeded synthetic reference: no alignment at
# a wrong locus is spared its true locus's dropped chain, however the read was laid out (as long as
# the true locus's indels shift it by at most -w), and the two pieces of a split read do not count
# against each other.
#
# Reads are 150 bases. T is a read's true locus: all 150 bases, with substitutions, and for some an
# indel, that leave one long exact run, so that T's seeds lie in one part of the read and its chain
# is dropped. Every other contig holds an exact piece of the read between random bases, the piece's
# neighbours differing from the read so the alignment cannot run on. Substitutions swap A with T and
# C with G, which no bisulfite conversion hides. Read positions are 0-based, half-open.
#
# Fixed reads (MAPQ is int(6.02 * (AS - XS) * (3 / ln(length))^2 + .499), at most 60):
#   budget   K holds [0,68); T's run is [91,150), 59 bases; 24 contigs hold [87,150), 63 bases,
#            more than are ever extended. K: 68M82S AS 68 XS 63, MAPQ 15. Charging only the chains
#            that were extended gives XS 0, MAPQ 60.
#   limit    the same with no T and 20 contigs, the most that are extended. They all align elsewhere
#            on the read, and none is left to count against K: XS 0, MAPQ 60.
#   overlap  P holds [72,150), K [0,75) and Q [34,113) with one substitution (AS 74). Q is secondary
#            to P, so K has no runner-up although Q overlaps it. T's run is [77,150). With -5, K is
#            the primary: 75M75S AS 75 XS 73, MAPQ 6. Taking Q for K's runner-up gives MAPQ 60.
#   rescue   K holds [0,75); m, beside the mate, holds [75,150) with five substitutions, which only
#            mate rescue finds (AS 50). T's run is [10,60). Both alignments are charged T's 50
#            bases: m's 75H75M has XS 49 (one below its AS) and MAPQ 2, not XS 0 and MAPQ 60.
#   below    K, beside the mate, holds [0,90); T's run is [66,150). With -T 91, K is still reported,
#            as a proper pair: 90M60S AS 90 XS 84, its own MAPQ 16 raised by the pair to 56, as with
#            the default -T.
#   apart    K holds [0,68); T's run is [91,150): 68M82S AS 68 XS 59, MAPQ 27. With --meth too,
#            on either strand, single-end and as either end of a pair.
#   del12, del25, ins12, ins25
#            K holds [0,80); T has an indel of that length next to read base 60, and its run is
#            [75,150). An alignment of T reaches the read's start through the indel, so K is charged
#            its 75 bases: 80M70S AS 80 XS 75, MAPQ 14. Stopping at the indel gives MAPQ 60.
#   split    K holds [0,80) and P [80,150), with no T: MAPQ 60 and XS 0. With --meth too.
#   alt      split, with a second copy of [0,80) on an ALT contig, which is no competitor of K: the
#            same.
#   kept     split, for --meth: the read keeps its C's, and P's locus continues with a copy of
#            [0,80) that has T for each C and five substitutions. The converted read would align
#            over it; the read itself has a mismatch at each C. The same.
#
# Random reads (python3's generator, seeded): K and up to nine other contigs with pieces of the
# read, on either side, some of them ALT contigs, some overlapping K; T's run is 46 to 58 bases, and
# about a third have an indel of 11 to 30 bases before it, where T still scores best end to end; the
# mate lies beside T, beside K, beside a piece only rescue finds, or nowhere near. T covers the
# whole read, so it overlaps every alignment of it, and each one reported elsewhere must have an XS
# of at least T's run (or AS - 1, the most a dropped chain is charged).
#   Checked single-end, paired (-I 400,50), paired with -T 75, and both under --meth.
#
# Every SAM is byte-identical across the SIMD tiers the host runs (@PG aside).
#
# Inputs (env vars):
#   BWA_MEM3       path to the bwa-mem3 binary under test
#   MEM_CLI_TIERS  (optional) tiers to run instead of every runnable one
#   MEM_CLI_KEEP   (optional) 1 keeps the work directory
# Needs python3 (standard library only). No staged inputs.

set -euo pipefail

# shellcheck source=test/framework/mem_cli.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/mem_cli.sh"

mem_cli_init dropped_chain_mapq
work="$MEM_CLI_WORK"

cat > "$work/gen.py" << 'EOF'
import random
import sys

out, n_random = sys.argv[1], int(sys.argv[2])
random.seed(20270101)
L = 150


def dna(n):
    return "".join("ACGT"[random.randrange(4)] for _ in range(n))


SWAP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(SWAP)[::-1]


def subst(s, at):
    return "".join(c.translate(SWAP) if i in at else c for i, c in enumerate(s))


contigs, alt, pairs = [], [], []


def piece(read, b, e):
    """read[b:e] between random bases that do not extend it"""
    left = read[b - 1].translate(SWAP) if b else ""
    right = read[e].translate(SWAP) if e < len(read) else ""
    return dna(300 - len(left)) + left + read[b:e] + right + dna(300 - len(right))


def beside(seq, mate):
    """seq with the mate's locus after it, for an insert size near 400"""
    return seq[: -290 if len(seq) > 600 else len(seq)] + dna(130) + rc(mate) + dna(200)


def add(name, seq, is_alt=False):
    contigs.append((name, seq))
    if is_alt:
        alt.append(name)


def pair(name, read, mate):
    pairs.append((name, read, mate))


def locus(read, at, p=0, gap=0):
    """read's locus: substitutions at `at`, and a deletion of gap bases before read base p or, when
    gap is negative, an insertion of read[p+gap:p]"""
    s = subst(read, at)
    return dna(300) + s[: p + min(gap, 0)] + dna(max(gap, 0)) + s[p:] + dna(300)


def fixed(name, t_at, pieces, mate_at=None, gap=0):
    read, mate = dna(L), dna(L)
    for p, b, e in pieces:
        s = piece(read, b, e)
        add(p + "." + name, beside(s, mate) if p == mate_at else s)
    if t_at:
        add("T." + name, locus(read, t_at, 60, gap))
    if mate_at is None:
        add("x." + name, dna(200) + rc(mate) + dna(200))
    return read, mate


pair("budget", *fixed("budget", {18, 36, 54, 72, 90}, [("K", 0, 68)] + [("d%d" % i, 87, 150) for i in range(24)]))

read, mate = fixed("overlap", {12, 28, 44, 60, 76}, [("P", 72, 150), ("K", 0, 75)])
add("Q.overlap", piece(subst(read, {70}), 34, 113))
pair("overlap", read, mate)

read, mate = dna(L), dna(L)
add("T.rescue", dna(300) + subst(read, {9, 60, 77, 92, 107, 122, 137}) + dna(300))
add("K.rescue", piece(read, 0, 75))
m = subst(read, {84, 99, 114, 129, 143})
add("m.rescue", beside(piece(m, 75, 150), mate))
pair("rescue", read, mate)

pair("below", *fixed("below", {16, 33, 50, 65}, [("K", 0, 90)], "K"))
pair("apart", *fixed("apart", {18, 36, 54, 72, 90}, [("K", 0, 68)]))
for gap, at in (12, {17, 34, 50, 74}), (25, {17, 34, 50, 74}), (-12, {17, 34, 74}), (-25, {17, 74}):
    name = "%s%d" % ("del" if gap > 0 else "ins", abs(gap))
    pair(name, *fixed(name, at, [("K", 0, 80)], None, gap))
pair("split", *fixed("split", None, [("K", 0, 80), ("P", 80, 150)]))

read, mate = fixed("alt", None, [("K", 0, 80), ("P", 80, 150)])
add("A.alt", piece(read, 0, 80), True)
pair("alt", read, mate)

kept = fixed("kept", None, [("K", 0, 80)])
add("P.kept", dna(300) + subst(kept[0][:80].replace("C", "T"), {8, 26, 44, 62, 79}) + kept[0][80:] + dna(300))

for i in range(n_random):
    read, mate = dna(L), dna(L)
    x = random.randrange(60, 81)
    at, p = [], random.randrange(7, 13)
    while p < L - random.randrange(46, 59):
        at.append(p)
        p += random.randrange(12, 21)
    last = at[-1]
    p, gap = random.randrange(45, last), random.randrange(11, 31) * random.choice([-1, 0, 0, 1])
    far = p + min(gap, 0)  # read[0:far] lies beyond the indel: worth crossing it?
    if far - 5 * sum(a < far for a in at) <= 6 + abs(gap):
        gap = 0
    flip = random.random() < 0.5
    near = random.choice(["T", "K", "m", ""])
    todo = [("T", locus(read, at, p, gap)), ("K", piece(read, 0, x))]
    for j in range(random.choice([0, 0, 1, 2, 3, 5, 9])):
        b = random.randrange(min(x, last - 3), last + 1)
        todo.append(("d%d" % j, piece(read, b, L - random.randrange(1, 7))))
    if random.random() < 0.4:
        b = random.randrange(25, 46)
        todo.append(("q", piece(read, b, b + random.randrange(60, 81))))
    if near == "m":
        todo.append(("m", piece(subst(read, range(x + 9, L, 15)), x, L)))
    if near == "":
        todo.append(("x", dna(200) + rc(mate) + dna(200)))
    random.shuffle(todo)
    for p, s in todo:
        if flip and p != "x":
            s = rc(s)
        add("%s.%d" % (p, i), beside(s, mate) if p == near else s, p[0] in "Kd" and random.random() < 0.15)
    name = "r%d_%d" % (i, L - 1 - last)
    pair(name, rc(read) if flip else read, mate)

pair("limit", *fixed("limit", None, [("K", 0, 68)] + [("d%d" % i, 87, 150) for i in range(20)]))

with open(out + ".fa", "w") as f:
    for name, s in contigs:
        f.write(">%s\n%s\n" % (name, s))
with open(out + ".alt", "w") as f:
    for name in alt:
        f.write("%s\t0\tT.budget\t1\t0\t10M\t*\t0\t0\t*\t*\n" % name)


def fastq(path, reads):
    with open(path, "w") as f:
        for name, s in reads:
            f.write("@%s\n%s\n+\n%s\n" % (name, s, "I" * len(s)))


fastq(out + ".1.fq", [(n, a) for n, a, _ in pairs])
fastq(out + ".2.fq", [(n, b) for n, _, b in pairs])
# The reads as either end and on either strand, converted as that end: read 1 C to T, read 2 G to A.
both = [(n, a, b) for n, a, b in pairs] + [(n + ".rev", rc(a), b) for n, a, b in pairs if n[0] != "r"]
both += [(n + ".end2", b, a) for n, a, b in pairs if n in ("apart", "split")]
fastq(out + ".meth.1.fq", [(n, a.replace("C", "T")) for n, a, _ in both] + [("kept", kept[0])])
fastq(out + ".meth.2.fq", [(n, b.replace("G", "A")) for n, _, b in both] + [("kept", kept[1])])
EOF

# Counts the random reads' alignments away from T, and those whose XS spares T's chain.
cat > "$work/check.py" << 'EOF'
import sys

n = 0
bad = []
for line in open(sys.argv[1]):
    c = line.rstrip("\n").split("\t")
    if line[0] == "@" or c[0][0] != "r" or "_" not in c[0]:
        continue
    flag = int(c[1])
    if flag & 0x184 or c[2][0] in "Tx":  # unmapped, secondary, the mate, or the true locus
        continue
    tags = {t[:2]: t[5:] for t in c[11:]}
    n += 1
    if int(tags["XS"]) < min(int(tags["AS"]) - 1, int(c[0].split("_")[1])):
        bad.append("%s:%s:MAPQ%s:XS%s" % (c[0], c[2], c[4], tags["XS"]))
print("%s %d %s" % ("many" if n >= int(sys.argv[2]) else "only %d" % n, len(bad), " ".join(bad[:3])))
EOF

ref="$work/$(mem_cli_ref_name plain)"
mref="$work/$(mem_cli_ref_name meth)"
python3 "$work/gen.py" "$work/r" 400
cp "$work/r.fa" "$ref"
cp "$work/r.alt" "$ref.alt"
cp "$work/r.fa" "$mref"
cp "$work/r.alt" "$mref.alt"
mem_cli_index "$ref"
mem_cli_index "$mref" --meth

se=("$ref" "$work/r.1.fq")
pe=(-I "400,50" "$ref" "$work/r.1.fq" "$work/r.2.fq")
runs=(se se5 pe peT91 peT75 methse methpe)

first_tier=""
for tier in $(mem_cli_tiers); do
    s() { printf '%s' "$work/$1.$tier.sam"; }
    mem_cli_mem "$tier" "$(s se)" --fast "${se[@]}"
    mem_cli_mem "$tier" "$(s se5)" --fast -5 "${se[@]}"
    mem_cli_mem "$tier" "$(s pe)" --fast "${pe[@]}"
    mem_cli_mem "$tier" "$(s peT91)" --fast -T 91 "${pe[@]}"
    mem_cli_mem "$tier" "$(s peT75)" --fast -T 75 "${pe[@]}"
    mem_cli_mem "$tier" "$(s methse)" --meth --fast "$mref" "$work/r.meth.1.fq"
    mem_cli_mem "$tier" "$(s methpe)" --meth --fast -I 400,50 "$mref" "$work/r.meth.1.fq" "$work/r.meth.2.fq"

    # expect_read <run> <qname> <end, "" single-end> <"RNAME POS CIGAR MAPQ AS XS">
    expect_read() {
        local rec
        rec="$(mem_cli_primary "$(s "$1")" "$2" "$3")"
        mem_cli_expect "$tier: $1 $2${3:+/$3} RNAME POS CIGAR MAPQ AS XS" "$4" \
            "$(mem_cli_col "$rec" 3) $(mem_cli_col "$rec" 4) $(mem_cli_col "$rec" 6) $(mem_cli_col "$rec" 5) $(mem_cli_tag "$rec" AS) $(mem_cli_tag "$rec" XS)"
    }
    expect_read se budget "" "K.budget 301 68M82S 15 68 63"
    expect_read pe budget 1 "K.budget 301 68M82S 15 68 63"
    expect_read se limit "" "K.limit 301 68M82S 60 68 0"
    expect_read pe limit 1 "K.limit 301 68M82S 60 68 0"
    expect_read se5 overlap "" "K.overlap 301 75M75S 6 75 73"
    expect_read pe below 1 "K.below 301 90M60S 56 90 84"
    expect_read peT91 below 1 "K.below 301 90M60S 56 90 84"
    # The rescued piece is the supplementary record: FLAG bits 0x800 and 0x40.
    rec="$(awk -F '\t' '$1 == "rescue" && int($2 / 2048) % 2 && int($2 / 64) % 2' "$(s pe)")"
    mem_cli_expect "$tier: pe rescue supplementary RNAME POS CIGAR MAPQ AS XS" "m.rescue 301 75H75M 2 50 49" \
        "$(mem_cli_col "$rec" 3) $(mem_cli_col "$rec" 4) $(mem_cli_col "$rec" 6) $(mem_cli_col "$rec" 5) $(mem_cli_tag "$rec" AS) $(mem_cli_tag "$rec" XS)"

    expect_read se apart "" "K.apart 301 68M82S 27 68 59"
    for name in del12 del25 ins12 ins25; do
        expect_read se "$name" "" "K.$name 301 80M70S 14 80 75"
        expect_read pe "$name" 1 "K.$name 301 80M70S 14 80 75"
    done
    expect_read se split "" "K.split 301 80M70S 60 80 0"
    expect_read se alt "" "K.alt 301 80M70S 60 80 0"
    expect_read pe alt 1 "K.alt 301 80M70S 60 80 0"
    expect_read methse kept "" "K.kept 301 80M70S 60 80 0"
    expect_read methpe kept 1 "K.kept 301 80M70S 60 80 0"
    for name in apart apart.rev; do
        expect_read methse "$name" "" "K.apart 301 68M82S 27 68 59"
        expect_read methpe "$name" 1 "K.apart 301 68M82S 27 68 59"
    done
    expect_read methpe apart.end2 2 "K.apart 301 68M82S 27 68 59"
    for name in split split.rev; do
        expect_read methse "$name" "" "K.split 301 80M70S 60 80 0"
        expect_read methpe "$name" 1 "K.split 301 80M70S 60 80 0"
    done
    expect_read methpe split.end2 2 "K.split 301 80M70S 60 80 0"

    for run in se pe peT75 methse methpe; do
        mem_cli_expect "$tier: $run random reads: alignments away from the true locus, and those spared its chain" \
            "many 0 " "$(python3 "$work/check.py" "$(s "$run")" 150)"
    done

    if [[ -z $first_tier ]]; then
        first_tier="$tier"
    else
        for run in "${runs[@]}"; do
            mem_cli_same_file "$run SAM identical, $first_tier vs $tier" \
                "$work/$run.$first_tier.sam" "$work/$run.$tier.sam"
        done
    fi
done

if [[ $(mem_cli_tiers | wc -l) -lt 2 ]]; then
    mem_cli_skip "SAM identical across tiers" "only one tier ($first_tier) runs on this host"
fi

if mem_cli_verdict; then
    echo "PASS: $MEM_CLI_VERDICT"
else
    echo "FAIL: $MEM_CLI_VERDICT"
    exit 1
fi
