#!/usr/bin/env bash
# test/regression/rescue_long_window.sh
#
# Regression (fg-labs/bwa-mem3#810): mate rescue must score reference windows of
# more than 32767 rows exactly, and the route a window takes must never change
# its result. The batched rescue kernels (kswv) took a lane group's row count,
# its longest window, as a 16-bit integer, so a group holding a longer window
# ran a negative or truncated count and lost its rescues, wherever the hits
# were; and they kept each job's score2 exclusion zone (its best row plus or
# minus the score over the largest match score) in 16 bits, so on a 32767-row
# window whose best hit ended near the last row the zone wrapped and the hit's
# own neighbourhood came back as score2 (XS equal to AS, MAPQ 0).
#
# The kernels now hold windows of up to 65535 rows. A window whose rows plus the
# mate's length pass 32768 runs on them only where that gives ksw_align2's
# result whatever else is staged (no 16-bit saturation, gap costs that fit the
# selected width, no --rescue-kmer narrowing; at any insertion gap open, 0
# included since #896) and, past 32767 rows, while the
# rescue round's staging budget (BWA3_RESCUE_LONG_STAGE_MB) has room; every
# other such window, and every window of more than 65535 rows, runs bwa's
# scalar ksw_align2 over the whole window.
#
# Fixtures (generated, seeded). Read 1 is an exact 100 bp forward copy at a
# random offset; read 2 is the reverse complement of the 100 bp ending `insert`
# bases downstream, with a mismatch every 12th base so it has no 19-mer seed and
# places only by rescue (AS 60).
#   A: one 60 kb contig, -I 20000,6000,34000,1, so every FR rescue window is
#      ~34.1 kb long (the kernels):
#        l_* pairs: insert 33,000..33,460 (hit ends past row 32767)
#        s_* pairs: insert 20,000..20,460 (hit ends near row 20,000)
#      Both classes failed before the fix: what mattered was the window's
#      length, not where the hit lies in it.
#   Z: the same contig, -I 20000,6000,32668,1, so every window has 32767 rows:
#        z_* pairs: insert 32,620..32,666 (hit ends within the zone's 60 rows
#        of row 32767)
#   B: one 150 kb contig, -I 40000,10000,70000,1, so every window is ~70.1 kb,
#      past the kernels' row limit (the scalar path):
#        x_* pairs: insert 68,800..69,260 (hit ends near row 69,000)
#   O: A's contig, read 2 also carrying 2-7 inserted bases every 25 bases,
#      aligned at -O 6,0 -E 1,1 (insertion gap open 0, where, until #886,
#      ksw_align2 missed stripe-crossing insertions that the kernels score).
#   P: A's layout, read 2 carrying one insertion of 1-3 bases after its 50th
#      base, aligned at -O 6,0 -E 1,6: also an insertion gap open of 0, but at
#      a scoring where the rescue pruning filter runs (it does not at O's).
#   K: one 150 kb contig, -I 30000,10000,60000,1 (~60.1 kb windows), read 2's
#      true hit 25 kb into the window and a weaker copy (5 more substitutions)
#      30 kb past it, aligned with --rescue-kmer=6 --rescue-band 17000, which
#      narrows the window to ~34.1 kb around the true hit, without the copy.
#   G: one ~200 kb contig holding 250 copies of a 100 bp block (read 1, so it
#      has 250 equal hits), each followed 150 bp on by its own random 100 bp.
#      Read 2 of pair p is the 100 bp after copy p mod 250, with a mismatch
#      every 12th base, so it is placed only by rescue and only at that copy. Aligned with -m 250
#      -I 350,20,400,300: each pair stages 250 jobs of 200-row windows, which
#      outgrows a thread's initial mate-rescue staging buffers (seqBufRef and
#      seqBufQer) within one rescue round.
#
# Asserts:
#   - A, Z and B, by default and under --compat=bwa-mem and --compat=bwa-mem2:
#     every read 2 has a mapped primary record on the reverse strand at its
#     true position, as 100M, with its mate at read 1's position; each Z read 2
#     also has MAPQ 60 and an XS below its AS. A and B at -t 1 and -t 4, which
#     must match byte for byte (a general determinism check: these lane groups
#     hold only long windows, so they do not reproduce the -t dependence a
#     mixed group had); on A, BWA3_RESCUE_LONG_STAGE_MB=0 (every long window on
#     ksw_align2) and =1 (a budget that fills part-way) must match the default.
#   - O, P and K, by default, at -t 1 and -t 4: budgets 0, 1 and the default
#     give the same output, and -t 4 the same as -t 1. Every O and P read 2
#     has a mapped primary record, and at least one carries an insertion (I) in
#     its CIGAR. On supported batched rescue tiers, O stages its long windows
#     for the kernels by default and none at budget 0 (BWA3_RESCUE_ROUND_STATS
#     jobs; pruning does not run at its scoring, so rows_kept cannot show it),
#     and P's long windows reach the pruning filter and the kernels by default
#     and not at budget 0 (BWA3_RESCUE_PRUNE_STATS jobs and rows_kept). The
#     filter keeps every row of P's windows (rows_kept equals rows_in), so no
#     window is proven empty or banded and no score2 is left pending: those
#     shortcuts are not exercised at an insertion gap open of 0 here. Budget 1
#     is identity-only for O and P: their 24 pairs can fit inside 1 MiB. O and
#     P under --compat=bwa-mem and --compat=bwa-mem2 at -t 1: budget 0 gives
#     the default budget's output, every read 2 is still rescued with at least
#     one carrying an insertion, and every record matches the default mode's on
#     columns 1-11, AS and XS (bwa-mem3 keeps the exact score there, #987). Each
#     K read 2 must report the weaker copy (XS 35, the whole window's score2),
#     as ksw_align2 over the unnarrowed window does.
#   - G: with pruning off (BWA3_RESCUE_PRUNE=0, so every window is staged in
#     full), -v 4 logs that mem_matesw_batch_pre grew both staging buffers; the
#     output at -v 4, at the default verbosity and with pruning on is the same,
#     and every read 2 is placed at its own copy, as 100M, with its mate there.
# Not vacuous: the read 2s aligned single-end are all unmapped (no seed), so
# their placement comes from mate rescue. On supported batched rescue tiers
# (NEON, AVX2 and AVX-512BW), A must report positive rows_kept at -t 1 and keep
# more rows for the kernels by default than at budget 1, and more at budget 1
# than at 0, so the default sends long windows to the kernels and budget 1
# splits them between the routes. Before the routing fix, O's and K's budgets
# gave different output; before #896, O's default run staged no job and P's
# filtered none (jobs and rows_kept 0).
#
# Any early exit fails: the script prints a FAIL: line and exits nonzero unless
# it reached its last check, so an abort that bash 3.2 would report as status 0
# (an unbound variable under set -u, then the EXIT trap) cannot pass.
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=test/framework/simd_tiers.sh
source "$SCRIPT_DIR/../framework/simd_tiers.sh"
if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
case "$BWA_MEM3" in
    /*) BIN="$BWA_MEM3" ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[ -x "$BIN" ] || {
    echo "FAIL: BWA_MEM3 ($BIN) is not executable" >&2
    exit 1
}

failed=0
completed=0
WORK="$(mktemp -d)"
# Bash 3.2 runs this trap with $? = 0 after a set -u abort, so the exit status
# alone cannot tell an early exit from a pass; `completed` is set after the last
# check only.
on_exit() {
    local rc=$?
    rm -rf "$WORK"
    if [[ $completed != 1 ]]; then
        [[ $failed == 1 ]] || echo "FAIL: rescue_long_window.sh stopped before its last check (status $rc)" >&2
        [[ $rc -ne 0 ]] || rc=1
    fi
    exit "$rc"
}
trap on_exit EXIT
cd "$WORK"
fail() {
    failed=1
    echo "FAIL: $*" >&2
    exit 1
}

# make_fixture <dir> <contig length> <-I max> <insertions 0/1/2> <class:base-insert:step>...:
# writes <dir>/ref.fa, r1.fq and r2.fq, 24 pairs per class, and indexes the contig.
# Read 1 starts early enough that its whole rescue window (-I max plus the read
# length) lies inside the contig, so no window is clipped short. With
# insertions 1, read 2 also carries 2-7 random inserted bases after every 25th
# base, and with insertions 2 one insertion of 1-3 random bases after its 50th
# base (either trimmed back to 100 bp). Read names carry the expected 1-based POS of
# read 2 and of read 1: <class>_<k>_<pos2>_<pos1>.
make_fixture() {
    local dir=$1 len=$2 wmax=$3 inserts=$4
    shift 4
    mkdir -p "$dir"
    awk -v ref="$dir/ref.fa" -v r1="$dir/r1.fq" -v r2="$dir/r2.fq" -v L="$len" -v W="$wmax" \
        -v inserts="$inserts" -v classes="$*" 'BEGIN {
        srand(810)
        split("A C G T", B, " ")
        comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"
        sub_["A"] = "C"; sub_["C"] = "G"; sub_["G"] = "T"; sub_["T"] = "A"
        seq = ""
        for (i = 0; i < L; i++) seq = seq B[int(rand() * 4) + 1]
        print ">c1" > ref
        for (i = 1; i <= L; i += 60) print substr(seq, i, 60) > ref
        q = ""
        for (i = 0; i < 100; i++) q = q "I"
        nc = split(classes, C, " ")
        for (c = 1; c <= nc; c++) {
            split(C[c], kv, ":")
            cls = kv[1]
            base = kv[2] + 0
            step = kv[3] + 0
            for (k = 0; k < 24; k++) {
                ins = base + step * k
                p1 = 1000 + int(rand() * (L - W - 2100))     # 0-based start of read 1
                p2 = p1 + ins - 100                          # 0-based start of read 2 (forward)
                frag = substr(seq, p2 + 1, 100)
                mut = ""
                for (i = 1; i <= 100; i++) {
                    b = substr(frag, i, 1)
                    mut = mut (i % 12 == 6 ? sub_[b] : b)
                    if (inserts == 1 && i % 25 == 13)
                        for (m = 2 + int(rand() * 6); m > 0; m--) mut = mut B[int(rand() * 4) + 1]
                    if (inserts == 2 && i == 50)
                        for (m = 1 + int(rand() * 3); m > 0; m--) mut = mut B[int(rand() * 4) + 1]
                }
                mut = substr(mut, 1, 100)
                rc = ""
                for (i = 100; i >= 1; i--) rc = rc comp[substr(mut, i, 1)]
                name = cls "_" k "_" (p2 + 1) "_" (p1 + 1)
                printf "@%s/1\n%s\n+\n%s\n", name, substr(seq, p1 + 1, 100), q > r1
                printf "@%s/2\n%s\n+\n%s\n", name, rc, q > r2
            }
        }
    }' < /dev/null || fail "could not write the fixture in $dir"
    index_fixture "$dir"
}

# make_kmer_fixture <dir>: fixture K (see the header). 24 pairs, read 1 at
# 1000 + 3500k, read 2's true copy at insert 25,000 + 20k, and a copy of the
# true 100 bp with 5 more substitutions at insert 55,000 (score 35 against
# read 2, whose own 8 mismatches it shares).
make_kmer_fixture() {
    local dir=$1
    mkdir -p "$dir"
    awk -v ref="$dir/ref.fa" -v r1="$dir/r1.fq" -v r2="$dir/r2.fq" 'BEGIN {
        srand(77)
        split("A C G T", B, " ")
        comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"
        sub_["A"] = "C"; sub_["C"] = "G"; sub_["G"] = "T"; sub_["T"] = "A"
        L = 150000
        for (i = 1; i <= L; i++) s[i] = B[int(rand() * 4) + 1]
        for (k = 0; k < 24; k++) {
            p1[k] = 1000 + 3500 * k
            p2[k] = p1[k] + 25000 - 100 + 20 * k              # 0-based start of the true copy
            far = p1[k] + 55000 - 100
            for (i = 1; i <= 100; i++) s[far + i] = s[p2[k] + i]
            for (m = 0; m < 5; m++) s[far + 11 + 18 * m] = sub_[s[far + 11 + 18 * m]]
        }
        seq = ""
        for (i = 1; i <= L; i++) seq = seq s[i]
        print ">c1" > ref
        for (i = 1; i <= L; i += 60) print substr(seq, i, 60) > ref
        q = ""
        for (i = 0; i < 100; i++) q = q "I"
        for (k = 0; k < 24; k++) {
            frag = substr(seq, p2[k] + 1, 100)
            mut = ""
            for (i = 1; i <= 100; i++) {
                b = substr(frag, i, 1)
                mut = mut (i % 12 == 6 ? sub_[b] : b)
            }
            rc = ""
            for (i = 100; i >= 1; i--) rc = rc comp[substr(mut, i, 1)]
            name = "k_" k "_" (p2[k] + 1) "_" (p1[k] + 1)
            printf "@%s/1\n%s\n+\n%s\n", name, substr(seq, p1[k] + 1, 100), q > r1
            printf "@%s/2\n%s\n+\n%s\n", name, rc, q > r2
        }
    }' < /dev/null || fail "could not write the fixture in $dir"
    index_fixture "$dir"
}

# make_grow_fixture <dir>: fixture G (see the header). 1032 pairs (a multiple of
# 24, in classes g0..g42 of 24 for check_placed), pair p's read 2 from copy
# p mod 250.
make_grow_fixture() {
    local dir=$1
    mkdir -p "$dir"
    awk -v ref="$dir/ref.fa" -v r1="$dir/r1.fq" -v r2="$dir/r2.fq" 'BEGIN {
        srand(885)
        split("A C G T", B, " ")
        comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"
        sub_["A"] = "C"; sub_["C"] = "G"; sub_["G"] = "T"; sub_["T"] = "A"
        NC = 250
        s = ""
        for (i = 0; i < 100; i++) s = s B[int(rand() * 4) + 1]
        seq = ""
        for (k = 0; k < NC; k++) {
            for (i = 0; i < 400; i++) seq = seq B[int(rand() * 4) + 1]
            pos1[k] = length(seq)                          # 0-based start of copy k of read 1
            gap = ""
            for (i = 0; i < 150; i++) gap = gap B[int(rand() * 4) + 1]
            tk = ""
            for (i = 0; i < 100; i++) tk = tk B[int(rand() * 4) + 1]
            v[k] = tk
            seq = seq s gap tk
        }
        for (i = 0; i < 400; i++) seq = seq B[int(rand() * 4) + 1]
        print ">c1" > ref
        for (i = 1; i <= length(seq); i += 60) print substr(seq, i, 60) > ref
        q = ""
        for (i = 0; i < 100; i++) q = q "I"
        for (p = 0; p < 1032; p++) {
            k = p % NC
            mut = ""
            for (i = 1; i <= 100; i++) {
                b = substr(v[k], i, 1)
                mut = mut (i % 12 == 6 ? sub_[b] : b)
            }
            rc = ""
            for (i = 100; i >= 1; i--) rc = rc comp[substr(mut, i, 1)]
            name = "g" int(p / 24) "_" p "_" (pos1[k] + 251) "_" (pos1[k] + 1)
            printf "@%s/1\n%s\n+\n%s\n", name, s, q > r1
            printf "@%s/2\n%s\n+\n%s\n", name, rc, q > r2
        }
    }' < /dev/null || fail "could not write the fixture in $dir"
    index_fixture "$dir"
}

# index_fixture <dir>: index <dir>/ref.fa and check that no read 2 of <dir>/r2.fq
# maps single-end (so every placement comes from mate rescue) and that it holds
# a multiple of 24 records.
index_fixture() {
    local dir=$1
    "$BIN" index "$dir/ref.fa" > "$dir/index.log" 2>&1 || {
        tail -5 "$dir/index.log" >&2
        fail "bwa-mem3 index failed in $dir"
    }
    "$BIN" mem -t 1 "$dir/ref.fa" "$dir/r2.fq" > "$dir/se.sam" 2> "$dir/se.err" || fail "$dir: single-end run failed"
    awk -F '\t' '
        /^@/ { next }
        { n++ }
        int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 && int($2 / 4) % 2 == 0 { m++ }
        END { exit (m > 0 || n == 0 || n % 24 != 0) }' "$dir/se.sam" \
        || fail "$dir: a read 2 maps single-end, or the record count is wrong, so the fixture does not force mate rescue"
}

# run_mem <out> <dir> <r1> <r2> <threads> <mode> <mem args> [VAR=value...]: aligns
# into <out>.sam (@PG removed), stderr in <out>.err. <mem args> is one
# space-separated word list (-I and any scoring or rescue options).
run_mem() {
    local out=$1 dir=$2 fq1=$3 fq2=$4 t=$5 mode=$6 args=$7
    shift 7
    local compat=()
    [ "$mode" = default ] || compat=(--compat "$mode")
    # shellcheck disable=SC2086 # $args is a word list
    env "$@" "$BIN" mem ${compat[@]+"${compat[@]}"} -t "$t" $args "$dir/ref.fa" "$dir/$fq1" "$dir/$fq2" \
        > "$out.raw" 2> "$out.err" \
        || {
            tail -5 "$out.err" >&2
            fail "$out: bwa-mem3 mem failed"
        }
    grep -v '^@PG' "$out.raw" > "$out.sam" || fail "$out: no output"
}

# check_placed <sam> <zone 0/1> <class>...: every read 2 primary is mapped, reverse
# strand, at the POS in its name, as 100M, with its mate on the same contig at
# read 1's POS, 24 per class; with zone 1 also MAPQ 60 and XS below AS.
check_placed() {
    local sam=$1 zone=$2
    shift 2
    local bad
    bad=$(awk -F '\t' -v classes="$*" -v zone="$zone" '
        /^@/ { next }
        int($2 / 128) % 2 == 1 && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
            split($1, f, "_")
            n[f[1]]++
            as = xs = -1
            for (i = 12; i <= NF; i++) {
                if (substr($i, 1, 5) == "AS:i:") as = substr($i, 6) + 0
                if (substr($i, 1, 5) == "XS:i:") xs = substr($i, 6) + 0
            }
            if (int($2 / 4) % 2 == 1 || int($2 / 16) % 2 == 0 || $3 != "c1" || $4 != f[3] || $6 != "100M" \
                || $7 != "=" || $8 != f[4]) print $1, $2, $3, $4, $6, $7, $8
            else if (zone && ($5 != 60 || as < 0 || xs >= as)) print $1, "MAPQ " $5, "AS " as, "XS " xs
        }
        END {
            nc = split(classes, C, " ")
            for (c = 1; c <= nc; c++) if (n[C[c]] != 24) print "missing read-2 primaries: " C[c] "=" n[C[c]] + 0
        }
    ' "$sam")
    [ -z "$bad" ] || {
        printf '%s\n' "$bad" | head -10 >&2
        fail "$sam: mate rescue missed, misplaced or misscored read 2 (above)"
    }
}

# same_at_budgets <prefix> <dir> <threads> <mem args>: the default run and runs at
# BWA3_RESCUE_LONG_STAGE_MB=0 and =1 give the same output; leaves <prefix>.sam.
same_at_budgets() {
    local p=$1 dir=$2 t=$3 args=$4 mb
    run_mem "$p" "$dir" r1.fq r2.fq "$t" default "$args"
    for mb in 0 1; do
        run_mem "${p}_mb$mb" "$dir" r1.fq r2.fq "$t" default "$args" BWA3_RESCUE_LONG_STAGE_MB=$mb
        cmp -s "$p.sam" "${p}_mb$mb.sam" \
            || fail "$p: BWA3_RESCUE_LONG_STAGE_MB=$mb output differs from the default ($args)"
    done
}

# The rows_kept counter of a run's [RESCUE_PRUNE] line: rows the pruning filter
# left for the kernels to run (empty when the line is missing).
rows_kept() { sed -n 's/^\[RESCUE_PRUNE\] .*rows_kept=\([0-9]*\).*/\1/p' "$1"; }

# The jobs= counter of a run's [RESCUE_PRUNE] line: rescue jobs the pruning
# filter saw (empty when the line is missing).
pruned_jobs() { sed -n 's/^\[RESCUE_PRUNE\] .* jobs=\([0-9]*\) .*/\1/p' "$1"; }

# check_rescued <sam> <class>: every read-2 primary of <class> (24) is mapped,
# and at least one carries an insertion in its CIGAR; sets rescued_ins to that
# count.
check_rescued() {
    local sam=$1 cls=$2 res n unmapped
    res=$(awk -F '\t' -v cls="$cls" '
        /^@/ { next }
        int($2 / 128) % 2 == 1 && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
            split($1, f, "_")
            if (f[1] != cls) next
            n++
            if (int($2 / 4) % 2 == 1) unmapped++
            else if ($6 ~ /I/) ins++
        }
        END { print n + 0, unmapped + 0, ins + 0 }' "$sam")
    read -r n unmapped rescued_ins <<< "$res"
    [ "$n" -eq 24 ] && [ "$unmapped" -eq 0 ] \
        || fail "$sam: $n read-2 primaries of class $cls with $unmapped unmapped; expected 24, all mapped by rescue"
    [ "$rescued_ins" -gt 0 ] \
        || fail "$sam: no read-2 primary of class $cls aligned with an insertion (the leg tested nothing)"
}

# The jobs= counter of a run's [rescue-rounds] line: rescue jobs staged for the
# kernels (empty when the line is missing).
staged_jobs() { sed -n 's/^\[rescue-rounds\] .* jobs=\([0-9]*\) .*/\1/p' "$1"; }

make_fixture A 60000 34000 0 l:33000:20 s:20000:20
make_fixture Z 60000 32668 0 z:32620:2
make_fixture B 150000 70000 0 x:68800:20
make_fixture O 60000 34000 1 o:33000:20
make_fixture P 60000 34000 2 p:33000:20
make_kmer_fixture K
make_grow_fixture G

A_ARGS="-I 20000,6000,34000,1"
for mode in default bwa-mem bwa-mem2; do
    for t in 1 4; do
        a="A/pe_${mode}_t$t"
        run_mem "$a" A r1.fq r2.fq "$t" "$mode" "$A_ARGS"
        check_placed "$a.sam" 0 l s
        for mb in 0 1; do
            run_mem "${a}_mb$mb" A r1.fq r2.fq "$t" "$mode" "$A_ARGS" BWA3_RESCUE_LONG_STAGE_MB=$mb
            cmp -s "$a.sam" "${a}_mb$mb.sam" \
                || fail "$mode -t $t: BWA3_RESCUE_LONG_STAGE_MB=$mb output differs from the default"
        done
        b="B/pe_${mode}_t$t"
        run_mem "$b" B r1.fq r2.fq "$t" "$mode" "-I 40000,10000,70000,1"
        check_placed "$b.sam" 0 x
    done
    cmp -s "A/pe_${mode}_t1.sam" "A/pe_${mode}_t4.sam" || fail "$mode: A, -t 4 output differs from -t 1"
    cmp -s "B/pe_${mode}_t1.sam" "B/pe_${mode}_t4.sam" || fail "$mode: B, -t 4 output differs from -t 1"
    # 32767-row windows whose best hit ends within the zone of row 32767.
    run_mem "Z/pe_$mode" Z r1.fq r2.fq 1 "$mode" "-I 20000,6000,32668,1"
    check_placed "Z/pe_$mode.sam" 1 z
done

# The routes must agree at an insertion gap open of 0 (with pruning off at O's
# scoring and on at P's) and under --rescue-kmer.
O_ARGS="-O 6,0 -E 1,1 -I 20000,6000,34000,1"
P_ARGS="-O 6,0 -E 1,6 -I 20000,6000,34000,1"
for t in 1 4; do
    same_at_budgets "O/pe_t$t" O "$t" "$O_ARGS"
    same_at_budgets "P/pe_t$t" P "$t" "$P_ARGS"
    same_at_budgets "K/pe_t$t" K "$t" "--rescue-kmer=6 --rescue-band 17000 -I 30000,10000,60000,1"
done
cmp -s O/pe_t1.sam O/pe_t4.sam || fail "O (-O 6,0): -t 4 output differs from -t 1"
cmp -s P/pe_t1.sam P/pe_t4.sam || fail "P (-O 6,0 -E 1,6): -t 4 output differs from -t 1"
check_rescued O/pe_t1.sam o
o_ins=$rescued_ins
check_rescued P/pe_t1.sam p
p_ins=$rescued_ins
# Under both --compat targets too, mate rescue keeps the exact score at an
# insertion gap open of 0 rather than reproducing the upstreams' striped-kernel
# under-score (#987): every O and P read 2 is still rescued, with an insertion,
# the kernels (default budget) and ksw_align2 (budget 0) agree, and each record
# matches the default run's on columns 1-11, AS and XS (the targets differ from
# the default only in other tags and the header).
alignment_fields() { # <sam>: columns 1-11 plus AS and XS of every record
    awk -F '\t' '
        /^@/ { next }
        {
            as = xs = "-"
            for (i = 12; i <= NF; i++) {
                if (substr($i, 1, 5) == "AS:i:") as = $i
                if (substr($i, 1, 5) == "XS:i:") xs = $i
            }
            line = $1
            for (i = 2; i <= 11; i++) line = line "\t" $i
            print line "\t" as "\t" xs
        }' "$1"
}
for mode in bwa-mem bwa-mem2; do
    for leg in O P; do
        if [ "$leg" = O ]; then args=$O_ARGS cls=o; else args=$P_ARGS cls=p; fi
        run_mem "$leg/pe_$mode" "$leg" r1.fq r2.fq 1 "$mode" "$args"
        run_mem "$leg/pe_${mode}_mb0" "$leg" r1.fq r2.fq 1 "$mode" "$args" BWA3_RESCUE_LONG_STAGE_MB=0
        cmp -s "$leg/pe_$mode.sam" "$leg/pe_${mode}_mb0.sam" \
            || fail "$leg ($args) under --compat=$mode: BWA3_RESCUE_LONG_STAGE_MB=0 output differs from the default"
        check_rescued "$leg/pe_$mode.sam" "$cls"
        alignment_fields "$leg/pe_t1.sam" > "$leg/fields_default"
        alignment_fields "$leg/pe_$mode.sam" > "$leg/fields_$mode"
        [ -s "$leg/fields_default" ] || fail "$leg: the default run wrote no records"
        cmp -s "$leg/fields_default" "$leg/fields_$mode" \
            || fail "$leg ($args) under --compat=$mode: records differ from the default run on columns 1-11, AS or XS"
    done
done
cmp -s K/pe_t1.sam K/pe_t4.sam || fail "K (--rescue-kmer): -t 4 output differs from -t 1"
bad=$(awk -F '\t' '
    /^@/ { next }
    int($2 / 128) % 2 == 1 && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
        n++
        xs = -1
        for (i = 12; i <= NF; i++) if (substr($i, 1, 5) == "XS:i:") xs = substr($i, 6) + 0
        if (int($2 / 4) % 2 == 1 || xs != 35) print $1, $2, $4, "XS " xs
    }
    END { if (n != 24) print "read-2 primaries: " n + 0 }' K/pe_t1.sam)
[ -z "$bad" ] || {
    printf '%s\n' "$bad" | head -10 >&2
    fail "K: a read 2 does not report the whole window's score2 (XS 35; above)"
}

# The mate-rescue staging buffers grow mid-round without changing any result.
G_ARGS="-m 250 -I 350,20,400,300"
run_mem G/grow_v4 G r1.fq r2.fq 1 default "-v 4 $G_ARGS" BWA3_RESCUE_PRUNE=0
for buf in seqBufRefs seqBufQers; do
    grep -q "Re-allocating (growing) $buf in mem_matesw_batch_pre" G/grow_v4.err \
        || fail "G: mem_matesw_batch_pre never grew $buf, so the grow path went untested"
done
g_classes=()
for ((c = 0; c < 43; c++)); do g_classes+=("g$c"); done
check_placed G/grow_v4.sam 0 "${g_classes[@]}"
run_mem G/grow G r1.fq r2.fq 1 default "$G_ARGS" BWA3_RESCUE_PRUNE=0
cmp -s G/grow_v4.sam G/grow.sam || fail "G: output at -v 4 differs from the default verbosity"
run_mem G/pruned G r1.fq r2.fq 1 default "$G_ARGS"
cmp -s G/grow.sam G/pruned.sam || fail "G: output with rescue pruning differs from without"

# Not vacuous where the build prunes: the default run sends A's long windows to
# the kernels, and budget 1 sends some of them.
for mb in default 1 0; do
    if [ "$mb" = default ]; then
        run_mem "A/stats_$mb" A r1.fq r2.fq 1 default "$A_ARGS" BWA3_RESCUE_PRUNE_STATS=1
    else
        run_mem "A/stats_$mb" A r1.fq r2.fq 1 default "$A_ARGS" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_LONG_STAGE_MB=$mb
    fi
done
rd=$(rows_kept A/stats_default.err)
r1=$(rows_kept A/stats_1.err)
r0=$(rows_kept A/stats_0.err)
# O's long windows at -O 6,0 go to the kernels by default and none at budget 0
# (#896). Pruning does not run at -O 6,0 -E 1,1 (rows_kept stays 0), so this
# counts the rescue jobs staged for the kernels instead; P's scoring prunes, so
# its long windows must reach the filter by default and not at budget 0.
# Budget 1 stays identity-only: O's and P's 24 pairs can fit inside 1 MiB.
run_mem O/stats_default O r1.fq r2.fq 1 default "$O_ARGS" BWA3_RESCUE_ROUND_STATS=1
run_mem O/stats_0 O r1.fq r2.fq 1 default "$O_ARGS" BWA3_RESCUE_ROUND_STATS=1 BWA3_RESCUE_LONG_STAGE_MB=0
cmp -s O/pe_t1.sam O/stats_default.sam || fail "O (-O 6,0): output with rescue round statistics differs"
cmp -s O/pe_t1.sam O/stats_0.sam || fail "O (-O 6,0): budget 0 output with rescue round statistics differs"
od=$(staged_jobs O/stats_default.err)
o0=$(staged_jobs O/stats_0.err)
run_mem P/stats_default P r1.fq r2.fq 1 default "$P_ARGS" BWA3_RESCUE_PRUNE_STATS=1
run_mem P/stats_0 P r1.fq r2.fq 1 default "$P_ARGS" BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_LONG_STAGE_MB=0
cmp -s P/pe_t1.sam P/stats_default.sam || fail "P (-O 6,0 -E 1,6): output with rescue pruning statistics differs"
cmp -s P/pe_t1.sam P/stats_0.sam || fail "P (-O 6,0 -E 1,6): budget 0 output with rescue pruning statistics differs"
pjd=$(pruned_jobs P/stats_default.err)
pj0=$(pruned_jobs P/stats_0.err)
prd=$(rows_kept P/stats_default.err)
pr0=$(rows_kept P/stats_0.err)
route_note="the kernels up to 65535 rows, split by the staging budget"
open0_note="also at -O x,0 (on the kernels, through the pruning filter at -E 1,6)"
simd_detect_tier "$BIN" || fail "could not determine the runtime SIMD tier for the route check"
case "$SIMD_HOST_TIER" in
    neon | avx2 | avx512bw)
        [ -n "$rd" ] && [ "$rd" -gt 0 ] \
            || fail "$SIMD_HOST_TIER: default long-window kernel activity is ${rd:-missing}; expected positive rows_kept"
        [ -n "$r1" ] && [ -n "$r0" ] && [ "$rd" -gt "$r1" ] && [ "$r1" -gt "$r0" ] \
            || fail "rows the kernels kept: default $rd, budget 1 ${r1:-none}, budget 0 ${r0:-none}; expected default > 1 > 0 (long windows on the kernels, split by the budget)"
        [ -n "$od" ] && [ "$od" -gt 0 ] \
            || fail "$SIMD_HOST_TIER: O (-O 6,0) staged ${od:-missing} rescue jobs for the kernels by default; expected its long windows there"
        [ -n "$o0" ] && [ "$o0" -eq 0 ] \
            || fail "$SIMD_HOST_TIER: O (-O 6,0) staged ${o0:-missing} rescue jobs for the kernels at budget 0; expected none"
        [ -n "$pjd" ] && [ "$pjd" -gt 0 ] && [ -n "$prd" ] && [ "$prd" -gt 0 ] \
            || fail "$SIMD_HOST_TIER: P (-O 6,0 -E 1,6) filtered ${pjd:-missing} rescue jobs keeping ${prd:-missing} rows by default; expected its long windows through the pruning filter to the kernels"
        [ -n "$pj0" ] && [ "$pj0" -eq 0 ] && [ -n "$pr0" ] && [ "$pr0" -eq 0 ] \
            || fail "$SIMD_HOST_TIER: P (-O 6,0 -E 1,6) filtered ${pj0:-missing} rescue jobs keeping ${pr0:-missing} rows at budget 0; expected none"
        ;;
    *)
        echo "SKIP: tier $SIMD_HOST_TIER has no supported batched rescue kernel, so the kernel-route check does not apply"
        route_note="route check skipped"
        open0_note="also at -O x,0"
        ;;
esac

completed=1
echo "PASS: mate rescue scores windows past 32767 rows ($route_note; ksw_align2 past 65535), and the 32767-row zone (default, --compat=bwa-mem, --compat=bwa-mem2; -t 1 == -t 4; budgets 0 == 1 == default, $open0_note with $o_ins and $p_ins insertion-bearing rescued read 2s, rescued with the default's alignments under both --compat targets too, and under --rescue-kmer); the rescue staging buffers grow mid-round with the same output"
