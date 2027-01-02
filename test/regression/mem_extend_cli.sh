#!/usr/bin/env bash
# test/regression/mem_extend_cli.sh
#
# End-to-end checks of the `bwa-mem3 mem` chaining and extension options that
# no other script reaches: chaining and the band (-w), z-drop (-d) and region
# patching, clipping (-L), the scoring options (-A, -B, -O, -E, -x), chain
# filtering (-N) and the XA options (-h, -z, -a). Each check runs under every
# SIMD tier this host can run (test/framework/mem_cli.sh: mem_cli_tiers), on the
# synthetic reference (test/fixtures/mem_synth.fa; the header of
# test/tools/mem_synth_ref.c lists its contigs and planted repeats), with every
# expected value worked out from the reference by hand. The kernels themselves
# are checked against oracles by unit tests (test/unit/:
# test_mem_extend_bsw_oracle.cpp, test_mem_extend_local_oracle.cpp,
# test_ksw_global2_oracle.cpp); this script checks that the options reach them
# and that the aligner commits what they decide. The byte-identity switches
# (BWAMEM3_DISABLE_BSW8, --keep-contained-ext, --no-band-cert, --dedup, the
# flat chaining index) and -t have scripts of their own (see README.md).
#
# Reads (positions 1-based on the synthetic reference; "mm at k" is a
# substitution at read base k by a base differing from the read there and from
# its two neighbours as already substituted, so no shifted placement scores
# better):
#   mm     ctg1:1001-1100, mm at 50            AS 99 - 4 = 95
#   c5f    ctg1:401-500, mm at 3               seed 4-100 (97); to the 5' end
#                                              97 - 4 + 2 = 95
#   c3f    ctg1:601-700, mm at 98              the same at the 3' end
#   c5r    reverse complement of ctg1:801-900 with mm at forward base 98: the
#          read's 5' end, at the right of the forward-strand CIGAR
#   del2   ctg1:1401-1450 + ctg1:1453-1502     50M2D50M (mem_cli_basics.sh's read)
#   ins2   ctg1:1601-1650 + 2 bases + ctg1:1651-1700, the bases differing from
#          the reference on either side        50M2I50M
#   zd     ctg1:2501-2600, mm at 51 and 52     100M, AS 98 - 8 = 90
#   zd3    ctg1:2701-2800, mm at 51, 52, 53    100M, AS 97 - 12 = 85
#   w10    ctg1:1301-1360 + ctg1:1371-1410     60M10D40M, AS 100 - (6 + 10) = 84
#          (bases 1360/1370 and 1361/1371 differ: one placement)
#   r2     ctg1:4001-4050 + ctg1:4059-4088 + ctg1:4097-4136: two 8-base
#          deletions, 50M8D28M8D42M, AS 120 - 2*(6 + 8) = 92. Each deletion
#          is checked at its leftmost equal-scoring placement: the second
#          moves 2 bases left (4087-4088 equal 4095-4096, 4086 does not equal
#          4094); the first cannot (4050 differs from 4058), though it could
#          equally sit one base right (4051 equals 4059)
#   inR    ctg1:2101-2200, inside block R (three exact copies)
#   inS    ctg1:3101-3200, inside block S (ctg2 copy with 5 mismatches here:
#          AS 95 - 20 = 75 at ctg2:2101)
#   l250   ctg1:3901-4150, mm at 2, 5, 246, 249  seed 6-245 (240), each end
#                                              240 - 8 + 3 = 235 <= 240 - 5
#   j41    ctg1:501-541, then ctg1:542-841 with every base replaced (A by C,
#          C by G, G by T, T by A): a 41-base seed, then 300 mismatches
#   split  ctg1:1001-1080 + ctg2:3001-3075, both unique: 80M75S, AS 80; ctg1:1081
#          and ctg2:3000 differ from the read there, so neither piece runs on
#   splitR reverse complement of split         the same record, FLAG 16
#   tie    ctg1:3102-3181 + ctg2:3001-3075: the first piece lies in block S, so
#          it has a weaker second chain on the same bases, in ctg2's copy of S
#   part   ctg1:1001-1150, mm at 16, 33, 50, 67, on a reference of ctg1, part of
#          ctg2 and a contig k that holds the read's first 90 bases exactly
#          between unrelated ones. True locus: 150M AS 130, seeds 68-150. k:
#          90M60S AS 90. partR: its reverse complement
#   apart  ctg1:2501-2650, mm at 18, 36, 54, 72, 90; k holds its first 68 bases.
#          True locus: 150M AS 125, seeds 91-150. k: 68M82S AS 68. apartR:
#          its reverse complement
#
# Checks:
#   -B        -B 6: mm AS 99 - 6 = 93, 100M, NM 1. -B 128 (the largest
#             accepted): each end mismatch is clipped, c5f 3S97M POS 404,
#             c3f 97M3S, c5r 97M3S, AS 97, since extending through it scores
#             97 - 128 + 2 = -29, at or below the clipped 97 less the default
#             -L 5 (92). The 128-bit 8-bit kernel once scored a -128 mismatch
#             as 0 (c5f 100M POS 401 AS 99).
#   -L        default: l250 5S240M5S POS 3906 AS 240 (235 <= 235: clipped at
#             -L 5 exactly). -L 2,3: c5f 3S97M POS 404, c3f 100M, c5r 97M3S;
#             -L 3,2: c5f 100M POS 401, c3f 97M3S, c5r 100M (clip when the
#             end-to-end score <= best - penalty; -L is 5',3' of the read).
#   -O -E     -O 3,9 -E 2,1: del2 AS 100 - (3 + 2*2) = 93, ins2 AS
#             100 - (9 + 2*1) = 89, CIGARs unchanged. -O 255 -E 1: del2's
#             deletion costs 255 + 2*1 = 257, more than either half scores, so
#             each half aligns alone: primary 50M50S AS 50 and supplementary
#             50H50M AS 50 at 1453, its only two records (the 8-bit extension
#             kernel holds o + e in a byte, where 256 was a free gap open).
#             -O 32766 -E 1: j41 41M300S AS 41. Past the seed the diagonal
#             falls by 4 a base to 41 - 40 = 1, then -3; no gap pays 32767
#             (the 128-bit 16-bit extension kernel, the one arm64 runs,
#             once opened a gap from -3 by a wrapping subtraction, scoring
#             it near 32767; the AVX2 and AVX-512BW kernels floor that
#             diagonal at 0 first). -O 6 -E 40000: j41 41M300S AS 41 too
#             (an extend above 32767 wrapped negative in every 16-bit
#             kernel, so extending a gap gained score).
#   -A -B     -A 2 -B 4 (an explicit -B is not scaled): mm AS 198 - 4 = 194.
#   -d        zd3 at -d 3 stops both extensions at the mismatches: primary
#             50M50S AS 50 and supplementary 53H47M AS 47, its only two
#             records. zd at -d 3 splits the same way, but the two regions
#             are patched back into one
#             record, 100M AS 90 (global score 90 / predicted 100 = 0.90, the
#             patch threshold; zd3's 85 / 100 is under it).
#   -w        -w 9: w10's seeds are 10 diagonals apart, out of one chain and out
#             of the band: primary 60M40S AS 60 + supplementary 60H40M AS 40,
#             its only two records;
#             -w 10: 60M10D40M AS 84. r2 at -w 8: one chain (diagonals 0, 8,
#             16, each step 8), but the second deletion is 16 off the first
#             seed's diagonal, outside band 8: only the band-doubling retry
#             reaches it, giving the full 50M8D28M8D42M AS 92 with MD
#             50^<4051-4058>28^<4087-4094>42 and NM 16.
#   -N        -N 1 drops every chain marked kept 1 or 2 (one that overlaps a
#             heavier chain): inR MAPQ 60 XS 0 no XA (its hit one of the three
#             equal copies); -N 2 keeps the first such chain: the primary and
#             the one XA hit are two different copies of R.
#   -h -z -a  inR's two other copies are not in XA at -h 1 (HN 2); inS's ctg2
#             hit (75) is in XA at -z 0.75 (also under --compat=bwa-mem, and
#             forced under --compat=bwa-mem2), not at -z 0.76; -a writes it as a
#             secondary record, ctg2:2101 100M NM 5 AS 75, beside the primary
#             ctg1:3101 100M NM 0 AS 100, and inR's two other
#             copies as secondaries (primary and secondaries the three copies).
#   --fast    drops split's 75-base chain before extension (75 < 0.95 * 80). That
#             chain covers the other part of the read, so it is no competitor of
#             the 80-base piece, which stays unique: MAPQ 60 and XS 0, as with
#             the chain never seen, for single-end reads and for pairs (whose
#             mates are unique on another contig, so they do not pair).
#             Charging it would give sub 75: XS 75 and MAPQ
#             int(6.02 * 5 * (3 / ln 80)^2 + .499) = 14. tie's second chain
#             is dropped too and covers the same bases, so it is charged: XS 19,
#             its weight (one 19-base run between ctg2's substitutions). MAPQ
#             stays 60, as it takes a competitor of at least 19 for granted.
#             part and apart: the gate keeps only k's chain (true chains 83 and
#             60, k's 90 and 68; 83 < 85, 60 < 64), so both are reported
#             clipped at the wrong locus. The true locus aligns end to end, so
#             its dropped chain counts although its seeds overlap part's
#             alignment by only 23 bases and apart's not at all: XS 83 and 60,
#             MAPQ int(6.02 * 7 * (3 / ln 90)^2 + .499) = 19 and
#             int(6.02 * 8 * (3 / ln 68)^2 + .499) = 24.
#   -x        intractg (-B 9 -O 16): mm AS 90, c5f 3S97M (97 - 9 + 2 = 90 <=
#             92); pacbio (-B 1 -O 1 -E 1 -L 0): mm AS 98, c5f 100M AS 98.
#   tiers     every SAM above is byte-identical across tiers (@PG aside).
#
# Inputs (env vars):
#   BWA_MEM3       path to the bwa-mem3 binary under test
#   MEM_CLI_TIERS  (optional) tiers to run instead of every runnable one
#   MEM_CLI_KEEP   (optional) 1 keeps the work directory
# No staged inputs: the reference is committed, the reads are sliced from it.

set -euo pipefail

# shellcheck source=test/framework/mem_cli.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/mem_cli.sh"

mem_cli_init mem_extend_cli
mem_cli_setup_synth
ref="$MEM_CLI_SYNTH"
work="$MEM_CLI_WORK"

# other_base <base>...: the first of A C G T that is none of the arguments.
other_base() {
    local b
    for b in A C G T; do
        case " $* " in
            *" $b "*) ;;
            *)
                echo "$b"
                return 0
                ;;
        esac
    done
}

# mutate <seq> <pos>...: substitute each 1-based position by a base differing
# from the read there and from its two neighbours.
mutate() {
    local s="$1" p
    shift
    for p in "$@"; do
        s="$(mem_cli_subst "$s" "$p" "$(other_base "${s:$((p - 1)):1}" "${s:$((p - 2)):1}" "${s:$p:1}")")"
    done
    printf '%s\n' "$s"
}

# record <sam> <qname> <flag-bit>: the one record of a read with that FLAG bit
# set (256 secondary, 2048 supplementary); empty when not exactly one.
record() {
    awk -F '\t' -v q="$2" -v bit="$3" '
        /^@/ || $1 != q { next }
        int($2 / bit) % 2 == 1 { rec = $0; n++ }
        END { if (n == 1) print rec }' "$1"
}

# fields <record>: "FLAG RNAME POS CIGAR AS" of a record.
fields() {
    printf '%s %s %s %s %s' "$(mem_cli_col "$1" 2)" "$(mem_cli_col "$1" 3)" "$(mem_cli_col "$1" 4)" \
        "$(mem_cli_col "$1" 6)" "$(mem_cli_tag "$1" AS)"
}

# locus <record>: "RNAME:<strand>POS", the form of an XA hit's locus.
locus() {
    local strand=+
    if (($(mem_cli_col "$1" 2) / 16 % 2)); then strand=-; fi
    printf '%s:%s%s' "$(mem_cli_col "$1" 3)" "$strand" "$(mem_cli_col "$1" 4)"
}

# loci_with_xa <record>: the record's locus and each XA hit's, sorted, one
# space apart.
loci_with_xa() {
    {
        locus "$1"
        echo
        mem_cli_tag "$1" XA | tr ';' '\n' | awk -F , 'NF { print $1 ":" $2 }'
    } | LC_ALL=C sort | paste -sd ' ' -
}

# read_loci <sam> <qname> <awk-condition>: the loci of the read's records for
# which the condition holds, sorted, one space apart.
read_loci() {
    awk -F '\t' -v q="$2" '
        !/^@/ && $1 == q && ('"$3"') { print $3 ":" (int($2 / 16) % 2 ? "-" : "+") $4 }' "$1" \
        | LC_ALL=C sort | paste -sd ' ' -
}

# The three exact copies of block R, as loci_with_xa and read_loci list them.
r_copies="ctg1:+2101 ctg2:+1101 ctg4:-201"

# of_r <loci>: "<n> of R", n the number of distinct copies of R among the
# loci, followed by any locus that is not a copy of R and any copy listed again,
# so a duplicate locus shows instead of passing for a second copy.
of_r() {
    tr ' ' '\n' <<< "$1" | LC_ALL=C sort | awk -v r="$r_copies" '
        BEGIN { split(r, c, " "); for (i in c) isr[c[i]] = 1 }
        NF && ($0 in isr) && !seen[$0]++ { n++; next }
        NF { other = other " " $0 }
        END { print (n + 0) " of R" other }'
}

# expect_primary <label> <sam> <qname> <"FLAG RNAME POS CIGAR AS">
expect_primary() {
    mem_cli_expect "$1: $3 FLAG RNAME POS CIGAR AS" "$4" "$(fields "$(mem_cli_primary "$2" "$3")")"
}

seq_at() { mem_cli_seq "$ref" "$@"; }

# The fixed reads (see the header).
r="$(seq_at ctg1 1001 100)"
mm="$(mutate "$r" 50)"
c5f="$(mutate "$(seq_at ctg1 401 100)" 3)"
c3f="$(mutate "$(seq_at ctg1 601 100)" 98)"
c5r="$(dna_revcomp "$(mutate "$(seq_at ctg1 801 100)" 98)")"
del2="$(seq_at ctg1 1401 50)$(seq_at ctg1 1453 50)"
ins_left="$(seq_at ctg1 1650 1)"
ins_right="$(seq_at ctg1 1651 1)"
ins2="$(seq_at ctg1 1601 50)$(other_base "$ins_right")$(other_base "$ins_left")$(seq_at ctg1 1651 50)"
zd="$(mutate "$(seq_at ctg1 2501 100)" 51 52)"
zd3="$(mutate "$(seq_at ctg1 2701 100)" 51 52 53)"
w10="$(seq_at ctg1 1301 60)$(seq_at ctg1 1371 40)"
l250="$(mutate "$(seq_at ctg1 3901 250)" 2 5 246 249)"
j41="$(seq_at ctg1 501 41)$(seq_at ctg1 542 300 | tr ACGT CGTA)"

r2="$(seq_at ctg1 4001 50)$(seq_at ctg1 4059 30)$(seq_at ctg1 4097 40)"
r2_md="50^$(seq_at ctg1 4051 8)28^$(seq_at ctg1 4087 8)42"
placed=yes
[[ "$(seq_at ctg1 4050 1)" != "$(seq_at ctg1 4058 1)" ]] || placed=no
[[ "$(seq_at ctg1 4087 2)" == "$(seq_at ctg1 4095 2)" ]] || placed=no
[[ "$(seq_at ctg1 4086 1)" != "$(seq_at ctg1 4094 1)" ]] || placed=no
[[ "$(seq_at ctg1 4051 1)" == "$(seq_at ctg1 4059 1)" ]] || placed=no
if [[ $placed != yes ]]; then
    echo "FAIL: mem_extend_cli: r2's deletions are not placed as the header says on this reference" >&2
    exit 1
fi

split="$(seq_at ctg1 1001 80)$(seq_at ctg2 3001 75)"
tie="$(seq_at ctg1 3102 80)$(seq_at ctg2 3001 75)"
if [[ "$(seq_at ctg1 1081 1)" == "${split:80:1}" || "$(seq_at ctg2 3000 1)" == "${split:79:1}" ]]; then
    echo "FAIL: mem_extend_cli: split's pieces run past their junction on this reference" >&2
    exit 1
fi

# The 10-base deletion has one placement only if it cannot shift by one.
if [[ "$(seq_at ctg1 1360 1)" == "$(seq_at ctg1 1370 1)" || "$(seq_at ctg1 1361 1)" == "$(seq_at ctg1 1371 1)" ]]; then
    echo "FAIL: mem_extend_cli: the w10 deletion is not uniquely placed on this reference" >&2
    exit 1
fi

{
    mem_cli_fq mm "$mm"
    mem_cli_fq c5f "$c5f"
    mem_cli_fq c3f "$c3f"
    mem_cli_fq c5r "$c5r"
    mem_cli_fq del2 "$del2"
    mem_cli_fq ins2 "$ins2"
    mem_cli_fq zd "$zd"
    mem_cli_fq zd3 "$zd3"
    mem_cli_fq w10 "$w10"
    mem_cli_fq r2 "$r2"
    mem_cli_fq inR "$(seq_at ctg1 2101 100)"
    mem_cli_fq inS "$(seq_at ctg1 3101 100)"
    mem_cli_fq l250 "$l250"
    mem_cli_fq j41 "$j41"
} > "$work/reads.fq"

# --fast on split reads: single-end, and as pairs whose mate lies on ctg3.
{
    mem_cli_fq split "$split"
    mem_cli_fq splitR "$(dna_revcomp "$split")"
    mem_cli_fq tie "$tie"
} > "$work/split.fq"
{
    mem_cli_fq split "$(seq_at ctg3 1001 100)"
    mem_cli_fq splitR "$(seq_at ctg3 1201 100)"
    mem_cli_fq tie "$(seq_at ctg3 1801 100)"
} > "$work/split.mate.fq"

# --fast on reads placed at the wrong locus: part and apart (see the header).
part="$(mutate "$(seq_at ctg1 1001 150)" 16 33 50 67)"
apart="$(mutate "$(seq_at ctg1 2501 150)" 18 36 54 72 90)"
k_part_next="$(seq_at ctg3 1001 1)"
k_apart_next="$(seq_at ctg3 1802 1)"
if [[ "$k_part_next" == "${part:90:1}" || "$k_apart_next" == "${apart:68:1}" ]]; then
    echo "FAIL: mem_extend_cli: contig k matches part or apart past the copied bases on this reference" >&2
    exit 1
fi
wref="$work/wrong.fa"
{
    printf '>ctg1\n%s\n' "$(seq_at ctg1 1 5000)"
    printf '>k\n%s%s%s%s%s\n' "$(seq_at ctg3 1 300)" "${part:0:90}" "$(seq_at ctg3 1001 300)" \
        "${apart:0:68}" "$(seq_at ctg3 1802 300)"
    printf '>ctg2\n%s\n' "$(seq_at ctg2 1 900)"
} > "$wref"
mem_cli_index "$wref"
{
    mem_cli_fq part "$part"
    mem_cli_fq partR "$(dna_revcomp "$part")"
    mem_cli_fq apart "$apart"
    mem_cli_fq apartR "$(dna_revcomp "$apart")"
} > "$work/wrong.fq"
{
    mem_cli_fq part "$(seq_at ctg2 101 100)"
    mem_cli_fq partR "$(seq_at ctg2 301 100)"
    mem_cli_fq apart "$(seq_at ctg2 501 100)"
    mem_cli_fq apartR "$(seq_at ctg2 701 100)"
} > "$work/wrong.mate.fq"

# Every run: a name and its options, run on reads.fq under each tier.
runs=(
    "default|"
    "b6|-B 6"
    "b128|-B 128"
    "l23|-L 2,3"
    "l32|-L 3,2"
    "oe|-O 3,9 -E 2,1"
    "o255|-O 255 -E 1"
    "o32766|-O 32766 -E 1"
    "e40000|-O 6 -E 40000"
    "a2b4|-A 2 -B 4"
    "d3|-d 3"
    "w8|-w 8"
    "w9|-w 9"
    "w10|-w 10"
    "n1|-N 1"
    "n2|-N 2"
    "h1|-h 1"
    "z75|-z 0.75"
    "z76|-z 0.76"
    "z75mem|--compat=bwa-mem -z 0.75"
    "z75mem2|--compat=bwa-mem2 -z 0.75 --compat-allow-divergent"
    "xa|-a"
    "intractg|-x intractg"
    "pacbio|-x pacbio"
)

# s <run-name>: that run's SAM under the current tier.
s() { printf '%s' "$work/$1.$tier.sam"; }

first_tier=""
for tier in $(mem_cli_tiers); do
    for run in "${runs[@]}"; do
        name="${run%%|*}"
        # shellcheck disable=SC2086 # the options are word-split on purpose
        mem_cli_mem "$tier" "$work/$name.$tier.sam" ${run#*|} "$ref" "$work/reads.fq"
    done

    # -B with the default -A.
    expect_primary "$tier: -B 6" "$(s b6)" mm "0 ctg1 1001 100M 93"
    mem_cli_expect "$tier: -B 6 mm NM" 1 "$(mem_cli_tag "$(mem_cli_primary "$(s b6)" mm)" NM)"
    expect_primary "$tier: -B 128" "$(s b128)" c5f "0 ctg1 404 3S97M 97"
    expect_primary "$tier: -B 128" "$(s b128)" c3f "0 ctg1 601 97M3S 97"
    expect_primary "$tier: -B 128" "$(s b128)" c5r "16 ctg1 801 97M3S 97"

    # -L: the 5' and 3' penalties, on both strands, at the boundary.
    expect_primary "$tier: default" "$(s default)" l250 "0 ctg1 3906 5S240M5S 240"
    expect_primary "$tier: -L 2,3" "$(s l23)" c5f "0 ctg1 404 3S97M 97"
    expect_primary "$tier: -L 2,3" "$(s l23)" c3f "0 ctg1 601 100M 97"
    expect_primary "$tier: -L 2,3" "$(s l23)" c5r "16 ctg1 801 97M3S 97"
    expect_primary "$tier: -L 3,2" "$(s l32)" c5f "0 ctg1 401 100M 97"
    expect_primary "$tier: -L 3,2" "$(s l32)" c3f "0 ctg1 601 97M3S 97"
    expect_primary "$tier: -L 3,2" "$(s l32)" c5r "16 ctg1 801 100M 97"

    # -O -E with deletion and insertion priced apart; -A with an explicit -B.
    expect_primary "$tier: -O 3,9 -E 2,1" "$(s oe)" del2 "0 ctg1 1401 50M2D50M 93"
    expect_primary "$tier: -O 3,9 -E 2,1" "$(s oe)" ins2 "0 ctg1 1601 50M2I50M 89"
    expect_primary "$tier: -O 255 -E 1" "$(s o255)" del2 "0 ctg1 1401 50M50S 50"
    mem_cli_expect "$tier: -O 255 -E 1 del2 supplementary" "2048 ctg1 1453 50H50M 50" "$(fields "$(record "$(s o255)" del2 2048)")"
    # shellcheck disable=SC2016 # an awk condition: its $n are awk fields
    mem_cli_expect "$tier: -O 255 -E 1 del2 records" 2 "$(mem_cli_count "$(s o255)" '$1 == "del2"')"
    expect_primary "$tier: -O 32766 -E 1" "$(s o32766)" j41 "0 ctg1 501 41M300S 41"
    expect_primary "$tier: -O 6 -E 40000" "$(s e40000)" j41 "0 ctg1 501 41M300S 41"
    expect_primary "$tier: -A 2 -B 4" "$(s a2b4)" mm "0 ctg1 1001 100M 194"

    # -d: the split z-drop causes, and the patch that undoes it.
    expect_primary "$tier: -d 3" "$(s d3)" zd3 "0 ctg1 2701 50M50S 50"
    mem_cli_expect "$tier: -d 3 zd3 supplementary" "2048 ctg1 2754 53H47M 47" "$(fields "$(record "$(s d3)" zd3 2048)")"
    # The primary and the supplementary are the read's only records: a
    # secondary or a duplicate would add one.
    # shellcheck disable=SC2016 # an awk condition: its $n are awk fields
    mem_cli_expect "$tier: -d 3 zd3 records" 2 "$(mem_cli_count "$(s d3)" '$1 == "zd3"')"
    expect_primary "$tier: -d 3 (patched)" "$(s d3)" zd "0 ctg1 2501 100M 90"
    # shellcheck disable=SC2016 # an awk condition: its $n are awk fields
    mem_cli_expect "$tier: -d 3 zd records" 1 "$(mem_cli_count "$(s d3)" '$1 == "zd"')"

    # -w: chaining, the band, and the band retry.
    expect_primary "$tier: -w 10" "$(s w10)" w10 "0 ctg1 1301 60M10D40M 84"
    expect_primary "$tier: -w 9" "$(s w9)" w10 "0 ctg1 1301 60M40S 60"
    mem_cli_expect "$tier: -w 9 w10 supplementary" "2048 ctg1 1371 60H40M 40" "$(fields "$(record "$(s w9)" w10 2048)")"
    # shellcheck disable=SC2016 # an awk condition: its $n are awk fields
    mem_cli_expect "$tier: -w 9 w10 records" 2 "$(mem_cli_count "$(s w9)" '$1 == "w10"')"
    expect_primary "$tier: -w 8 (band retry)" "$(s w8)" r2 "0 ctg1 4001 50M8D28M8D42M 92"
    rec="$(mem_cli_primary "$(s w8)" r2)"
    mem_cli_expect "$tier: -w 8 r2 MD NM" "$r2_md 16" "$(mem_cli_tag "$rec" MD) $(mem_cli_tag "$rec" NM)"

    # -N: chains extended.
    rec="$(mem_cli_primary "$(s n1)" inR)"
    hit="$(mem_cli_col "$rec" 3):$(mem_cli_col "$rec" 4):$(mem_cli_col "$rec" 2)"
    case "$hit" in
        ctg1:2101:0 | ctg2:1101:0 | ctg4:201:16) hit=one-of-R ;;
    esac
    mem_cli_expect "$tier: -N 1 inR hit MAPQ AS XS XA" "one-of-R 60 100 0 " \
        "$hit $(mem_cli_col "$rec" 5) $(mem_cli_tag "$rec" AS) $(mem_cli_tag "$rec" XS) $(mem_cli_tag "$rec" XA)"
    mem_cli_expect "$tier: -N 2 inR primary and XA loci" "2 of R" \
        "$(of_r "$(loci_with_xa "$(mem_cli_primary "$(s n2)" inR)")")"

    # -h, -z, -a.
    rec="$(mem_cli_primary "$(s h1)" inR)"
    mem_cli_expect "$tier: -h 1 inR XA HN" " 2" "$(mem_cli_tag "$rec" XA) $(mem_cli_tag "$rec" HN)"
    mem_cli_expect "$tier: -z 0.75 inS XA" "ctg2,+2101,100M,5;" "$(mem_cli_tag "$(mem_cli_primary "$(s z75)" inS)" XA)"
    # The ratio takes effect where --compat accepts -z, and where it is forced.
    mem_cli_expect "$tier: --compat=bwa-mem -z 0.75 inS XA" "ctg2,+2101,100M,5;" \
        "$(mem_cli_tag "$(mem_cli_primary "$(s z75mem)" inS)" XA)"
    mem_cli_expect "$tier: forced --compat=bwa-mem2 -z 0.75 inS XA" "ctg2,+2101,100M,5;" \
        "$(mem_cli_tag "$(mem_cli_primary "$(s z75mem2)" inS)" XA)"
    # An absent primary also gives an empty XA, so require the one primary first.
    # shellcheck disable=SC2016 # an awk condition: its $n are awk fields
    mem_cli_expect "$tier: -z 0.76 inS exactly one primary" 1 \
        "$(mem_cli_count "$(s z76)" '$1 == "inS" && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0')"
    mem_cli_expect "$tier: -z 0.76 inS XA" "" "$(mem_cli_tag "$(mem_cli_primary "$(s z76)" inS)" XA)"
    expect_primary "$tier: -a" "$(s xa)" inS "0 ctg1 3101 100M 100"
    mem_cli_expect "$tier: -a inS primary NM" 0 "$(mem_cli_tag "$(mem_cli_primary "$(s xa)" inS)" NM)"
    rec="$(record "$(s xa)" inS 256)"
    mem_cli_expect "$tier: -a inS secondary" "256 ctg2 2101 100M 75 5" "$(fields "$rec") $(mem_cli_tag "$rec" NM)"
    # shellcheck disable=SC2016 # an awk condition: its $n are awk fields
    mem_cli_expect "$tier: -a inR primary and secondary loci" "$r_copies" \
        "$(read_loci "$(s xa)" inR 'int($2 / 2048) % 2 == 0')"
    # shellcheck disable=SC2016 # an awk condition: its $n are awk fields
    mem_cli_expect "$tier: -a inR exactly one primary, at a copy of R" "1 of R" \
        "$(of_r "$(read_loci "$(s xa)" inR 'int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0')")"

    # -x presets.
    expect_primary "$tier: -x intractg" "$(s intractg)" mm "0 ctg1 1001 100M 90"
    expect_primary "$tier: -x intractg" "$(s intractg)" c5f "0 ctg1 404 3S97M 97"
    expect_primary "$tier: -x pacbio" "$(s pacbio)" mm "0 ctg1 1001 100M 98"
    expect_primary "$tier: -x pacbio" "$(s pacbio)" c5f "0 ctg1 401 100M 98"

    # --fast: a dropped chain counts against an alignment's MAPQ unless it is shown to align to
    # another part of the read.
    mem_cli_mem "$tier" "$work/splitse.$tier.sam" --fast "$ref" "$work/split.fq"
    mem_cli_mem "$tier" "$work/splitpe.$tier.sam" --fast "$ref" "$work/split.fq" "$work/split.mate.fq"
    mem_cli_mem "$tier" "$work/wrongse.$tier.sam" --fast "$wref" "$work/wrong.fq"
    mem_cli_mem "$tier" "$work/wrongpe.$tier.sam" --fast "$wref" "$work/wrong.fq" "$work/wrong.mate.fq"
    # <layout> <end of the pair, "" single-end> <FLAG of a forward R1> <of a reverse one>.
    for layout in "se  0 16" "pe 1 65 81"; do
        end=""
        [[ $layout == pe* ]] && end=1
        # shellcheck disable=SC2086 # the fields are word-split on purpose
        set -- $layout
        fwd="${*: -2:1}"
        rev="${*: -1}"
        # expect_fast <sam> <qname> <"FLAG POS CIGAR MAPQ AS XS">
        expect_fast() {
            rec="$(mem_cli_primary "$(s "$1")" "$2" "$end")"
            mem_cli_expect "$tier: --fast $1 $2 FLAG RNAME POS CIGAR MAPQ AS XS" "$3" \
                "$(mem_cli_col "$rec" 2) $(mem_cli_col "$rec" 3) $(mem_cli_col "$rec" 4) $(mem_cli_col "$rec" 6) $(mem_cli_col "$rec" 5) $(mem_cli_tag "$rec" AS) $(mem_cli_tag "$rec" XS)"
        }
        expect_fast "split$1" split "$fwd ctg1 1001 80M75S 60 80 0"
        expect_fast "split$1" splitR "$rev ctg1 1001 80M75S 60 80 0"
        expect_fast "split$1" tie "$fwd ctg1 3102 80M75S 60 80 19"
        expect_fast "wrong$1" part "$fwd k 301 90M60S 19 90 83"
        expect_fast "wrong$1" partR "$rev k 301 90M60S 19 90 83"
        expect_fast "wrong$1" apart "$fwd k 691 68M82S 24 68 60"
        expect_fast "wrong$1" apartR "$rev k 691 68M82S 24 68 60"
    done

    if [[ -z $first_tier ]]; then
        first_tier="$tier"
    else
        for name in splitse splitpe wrongse wrongpe; do
            mem_cli_same_file "$name SAM identical, $first_tier vs $tier" \
                "$work/$name.$first_tier.sam" "$work/$name.$tier.sam"
        done
        for run in "${runs[@]}"; do
            name="${run%%|*}"
            mem_cli_same_file "$name SAM identical, $first_tier vs $tier" \
                "$work/$name.$first_tier.sam" "$work/$name.$tier.sam"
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
