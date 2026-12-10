#!/usr/bin/env bash
set -euo pipefail
# test/regression/seed_scratch_mixed_blocks.sh
#
# Regression (#837): the per-read seeding arrays (min_intv_ar, query_pos_ar,
# rid) must hold every block's reads and re-seed positions, on every block a
# thread runs, not just its first.
#
# Seeding writes those arrays at [0, nseq) (one entry per read) and at
# [0, pos) (one entry per round-1 SMEM that is re-seeded). They used to be
# resized only when the block's base count reached the SMEM array's capacity,
# which seeding itself raises, so after a thread's first block they kept that
# block's size. Two inputs overran them:
#
#   - mixed lengths: a block of short reads, then blocks of long
#     low-complexity reads whose re-seed list outgrows the first block's base
#     count. A release build crashed later in an unrelated allocation; an
#     AddressSanitizer build reports a heap-buffer-overflow at rid[pos].
#   - more reads than bases: a block of mostly zero-length reads (as trimmers
#     emit) overran the per-read init loop even on a thread's first block.
#
# The fixture is generated inline: a 20 kb random reference with a (TG)x25
# repeat in the middle. Leg 1 maps 2,048 single-end reads at -t 1: one 400-base
# random read, 1,023 20-base random reads, then 1,024 (TG)n reads of 250-349
# bases. --dedup-reads off keeps the repeat reads, which are near-duplicates,
# from being memoized out of the block. Leg 2 maps 3,000 reads, every 700th an
# 8-mer and the rest empty, single-end; leg 3 maps the same reads as 1,500
# interleaved pairs (-p, mates sharing a name, so they take the paired-end
# path, which the leg checks). Block boundaries come from the work-item layout
# (single-end blocks shrink with the reads left and depend on -t; paired-end
# blocks follow the build's batch size), so rather than assume a layout, each
# run checks from its trace that it reaches the regime below.
#
# Each run must exit 0, emit records for every read, and print no
# AddressSanitizer report. The script is meant to run against an ASAN=1 build
# too (CI does), where an overrun fails the run even when it corrupts nothing
# visible. Not vacuous: each run is at -v 4, where mem_collect_smem prints a
# "seeding block:" line per block (reads, bases, matchArray capacity, re-seed
# positions, seed-array capacity). From those lines the script replays the old
# sizing (the arrays took a block's base count only when it reached the
# matchArray capacity) and requires a block that needs more than that old size:
# more re-seed positions (leg 1) or more reads (legs 2 and 3).
#
# Inputs:
#   BWA_MEM3 - the bwa-mem3 binary under test: a bare command name resolved via
#              PATH, or a path to the binary (a relative path is made absolute
#              before the script changes directory).
if [ -z "${BWA_MEM3:-}" ]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
case "$BWA_MEM3" in
    */*) BWA_MEM3="$(cd "$(dirname "$BWA_MEM3")" && pwd)/$(basename "$BWA_MEM3")" ;;
esac
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}

# Stop at the first AddressSanitizer report, with a nonzero exit.
export ASAN_OPTIONS="${ASAN_OPTIONS:+$ASAN_OPTIONS:}abort_on_error=1:halt_on_error=1"

# Park-Miller LCG: exact in awk's doubles (16807 * 2^31 < 2^53), so the
# fixture is identical on every host.
awk 'BEGIN {
    x = 837; split("A C G T", b, " ")
    s = ""
    for (i = 0; i < 10000; i++) { x = (x * 16807) % 2147483647; s = s b[x % 4 + 1] }
    for (i = 0; i < 25; i++) s = s "TG"
    for (i = 0; i < 10000; i++) { x = (x * 16807) % 2147483647; s = s b[x % 4 + 1] }
    print ">ctg"
    for (i = 1; i <= length(s); i += 60) print substr(s, i, 60)
}' > ref.fa

# Leg 1 reads: r0 is 400 random bases, r1-r1023 20 random bases, and
# r1024-r2047 (TG)n of 250 + (i * 7) % 100 bases starting at phase i % 2.
awk 'BEGIN {
    x = 4242; split("A C G T", b, " ")
    tg = ""
    for (i = 0; i < 200; i++) tg = tg "TG"
    for (i = 0; i < 2048; i++) {
        if (i < 1024) {
            len = (i == 0) ? 400 : 20
            seq = ""
            for (j = 0; j < len; j++) { x = (x * 16807) % 2147483647; seq = seq b[x % 4 + 1] }
        } else {
            len = 250 + (i * 7) % 100
            seq = substr(tg, i % 2 + 1, len)
        }
        q = seq
        gsub(/./, "I", q)
        printf "@r%d\n%s\n+\n%s\n", i, seq, q
    }
}' > mixed.fq

# Leg 2 reads: r0, r700, ... are 8-mers, every other read is empty. Leg 3 is
# the same sequence with each consecutive pair named alike (p0, p0, p1, p1, ...),
# so -p pairs them.
for leg in se pe; do
    awk -v pe="$([ "$leg" = pe ] && echo 1 || echo 0)" 'BEGIN {
        for (i = 0; i < 3000; i++) {
            name = pe ? sprintf("p%d", int(i / 2)) : sprintf("r%d", i)
            if (i % 700 == 0) printf "@%s\nACGTTGCA\n+\nIIIIIIII\n", name
            else printf "@%s\n\n+\n\n", name
        }
    }' > "empty_$leg.fq"
done

"$BWA_MEM3" index ref.fa > index.log 2>&1 || {
    tail -5 index.log >&2
    fail "index exited nonzero"
}

# The diagnosis in a mem log: its AddressSanitizer or fatal-error lines, else its tail.
report() {
    grep -E '(ERROR|SUMMARY): AddressSanitizer|Abort!' "$1" >&2 || tail -20 "$1" >&2
}

# Map one leg and check its records. $1 is a label, $2 the reads, $3 the
# number of read names, $4 what the old sizing must fall short of (reseed: the
# re-seed positions; reads: the read count), $5 se or pe; the rest are mem options.
check_leg() {
    local label="$1" reads="$2" n_names="$3" need="$4" layout="$5"
    shift 5
    if ! "$BWA_MEM3" mem -v 4 -t 1 --dedup-reads off "$@" ref.fa "$reads" > "$label.sam" 2> "$label.err"; then
        report "$label.err"
        fail "$label: mem exited nonzero"
    fi
    if grep -q AddressSanitizer "$label.err"; then
        report "$label.err"
        fail "$label: AddressSanitizer report"
    fi
    # Each "[tid] seeding block: reads=N bases=B smem_cap=M reseed=P seed_ar_cap=C"
    # line (mem_collect_smem) is one block. smem_cap is the matchArray capacity after
    # the block's sizing, so smem_cap == bases marks a block whose bases reached the
    # old capacity: the old gate (bases >= matchArray capacity) fired there and sized
    # the arrays to its bases, and on any other block they kept their size. A block
    # whose reads or re-seed positions exceed that is one the old arrays overran.
    local stats blocks overruns
    stats=$(awk -v need="$need" '/ seeding block: / {
            split("", v)
            for (i = 4; i <= NF; i++) { split($i, kv, "="); v[kv[1]] = kv[2] + 0 }
            t = $1; blocks++
            if (v["smem_cap"] == v["bases"]) old[t] = v["bases"]
            if (v[need] > old[t] + 0) n++
        }
        END { printf "%d %d\n", blocks, n }' "$label.err")
    read -r blocks overruns <<< "$stats"
    [ "$blocks" -gt 0 ] \
        || fail "$label: no \"seeding block:\" lines at -v 4 (has the mem_collect_smem trace changed?)"
    [ "$overruns" -gt 0 ] \
        || fail "$label: no block needs more $need than the old sizing gave (fixture no longer reaches the #837 regime)"
    # Names, records, and the records with FLAG 0x1 (paired).
    local counts names records paired
    counts=$(awk '/^@/ { next }
        { if (!($1 in seen)) { seen[$1] = 1; n++ } t++; if (int($2 / 1) % 2 == 1) p++ }
        END { printf "%d %d %d\n", n, t, p }' "$label.sam")
    read -r names records paired <<< "$counts"
    [ "$names" -eq "$n_names" ] || fail "$label: expected records for all $n_names read names, got $names"
    if [ "$layout" = pe ]; then
        grep -q " 0 single-end sequences; $((2 * n_names)) paired-end sequences" "$label.err" \
            || fail "$label: -p did not pair the reads (expected \"0 single-end sequences; $((2 * n_names)) paired-end sequences\" in the log)"
        [ "$paired" -eq "$records" ] && [ "$records" -ge $((2 * n_names)) ] \
            || fail "$label: expected paired records (FLAG 0x1) for both mates of all $n_names pairs, got $paired of $records"
    else
        [ "$paired" -eq 0 ] || fail "$label: $paired single-end records carry FLAG 0x1"
    fi
    echo "  ok: $label ($records records for $names names; $overruns of $blocks blocks need more $need than the old arrays held)"
}

check_leg mixed mixed.fq 2048 reseed se
check_leg empty_se empty_se.fq 3000 reads se
check_leg empty_pe empty_pe.fq 1500 reads pe -p

echo "PASS: seed_scratch_mixed_blocks (mixed-length and mostly-empty blocks fit the per-read seeding arrays)"
