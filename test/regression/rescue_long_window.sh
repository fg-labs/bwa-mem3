#!/usr/bin/env bash
# test/regression/rescue_long_window.sh
#
# Regression (fg-labs/bwa-mem3#810): mate rescue must score a reference window
# exactly when the batched rescue kernels (kswv) cannot hold it. The kernels take
# a lane group's row count, its longest window, as a 16-bit integer, and keep each
# job's score2 exclusion zone (its best row te plus or minus val, the score over
# the largest match score) in 16 bits too. A window whose rows plus the mate's
# length exceed 32768 (kswv_window_fits) therefore runs the scalar ksw_align2, as
# bwa does. Enqueued on the kernels instead:
#   - a window longer than 32767 rows gives its lane group a row count that is
#     negative (no rows run) or truncated (hits past the truncated count lost),
#     so every rescue in the group is lost or misplaced, wherever its hit is;
#   - a window of at most 32767 rows whose best hit ends within val rows of row
#     32767 wraps the zone, which then excludes nothing, so the best hit's own
#     neighbourhood is reported as score2: XS equals AS and MAPQ drops to 0.
#
# Fixture (generated, seeded): one 60 kb random contig and 3 x 24 read pairs.
# Read 1 is an exact 100 bp forward copy at a random offset; read 2 is the
# reverse complement of the 100 bp ending `insert` bases downstream, with a
# mismatch every 12th base so it has no 19-mer seed and places only by rescue
# (AS 60, so val = 60).
#   l_* pairs: insert 33,000..33,460 (hit ends past row 32767)
#   s_* pairs: insert 20,000..20,460 (hit ends near row 20,000)
#   z_* pairs: insert 32,620..32,666 (hit ends within 60 rows of row 32767)
# Leg 1 (row limit) aligns the l_* and s_* pairs with -I 20000,6000,34000,1, so
# every FR rescue window is ~34.1 kb long: both classes need the scalar route,
# since what matters is the window's length, not where the hit lies in it.
# Leg 2 (score2 zone) aligns the z_* pairs with -I 20000,6000,32668,1, so every
# FR rescue window has 32668 - 1 + 100 = 32767 rows: within the row limit, but
# te + val passes 32767, so only the zone half of kswv_window_fits routes them.
#
# Asserts, by default and under --compat=bwa-mem and --compat=bwa-mem2: every
# read 2 has a mapped primary record on the reverse strand at its true position,
# as 100M, with its mate at read 1's position
# (leg 1 at -t 1 and -t 4, leg 2 at -t 1); in leg 2 each also has MAPQ 60 and an
# XS below its AS; and leg 1's output is the same at -t 4 as at -t 1 (a general
# determinism check: this fixture's lane groups hold only long windows, so it
# does not reproduce the -t dependence a mixed group had).
# Not vacuous: the read 2s aligned single-end are all unmapped (no seed), so
# their placement comes from mate rescue.
#
# Any early exit fails: the script prints a FAIL: line and exits nonzero unless
# it reached its last check, so an abort that bash 3.2 would report as status 0
# (an unbound variable under set -u, then the EXIT trap) cannot pass.
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
set -euo pipefail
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

# Read names carry the expected 1-based POS of read 2 and of read 1:
# <class>_<k>_<pos2>_<pos1>.
# The l_* and s_* pairs go to r1.fq / r2.fq, the z_* pairs to z1.fq / z2.fq.
awk -v ref="ref.fa" -v r1="r1.fq" -v r2="r2.fq" -v z1="z1.fq" -v z2="z2.fq" 'BEGIN {
    srand(810)
    split("A C G T", B, " ")
    comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"
    sub_["A"] = "C"; sub_["C"] = "G"; sub_["G"] = "T"; sub_["T"] = "A"
    L = 60000
    seq = ""
    for (i = 0; i < L; i++) seq = seq B[int(rand() * 4) + 1]
    print ">c1" > ref
    for (i = 1; i <= L; i += 60) print substr(seq, i, 60) > ref
    q = ""
    for (i = 0; i < 100; i++) q = q "I"
    for (c = 0; c < 3; c++) {
        cls = c == 0 ? "l" : c == 1 ? "s" : "z"
        base = c == 0 ? 33000 : c == 1 ? 20000 : 32620
        step = c == 2 ? 2 : 20
        o1 = c == 2 ? z1 : r1
        o2 = c == 2 ? z2 : r2
        for (k = 0; k < 24; k++) {
            ins = base + step * k
            p1 = 1000 + int(rand() * 20000)          # 0-based start of read 1
            p2 = p1 + ins - 100                      # 0-based start of read 2 (forward)
            frag = substr(seq, p2 + 1, 100)
            mut = ""
            for (i = 1; i <= 100; i++) {
                b = substr(frag, i, 1)
                mut = mut (i % 12 == 6 ? sub_[b] : b)
            }
            rc = ""
            for (i = 100; i >= 1; i--) rc = rc comp[substr(mut, i, 1)]
            name = cls "_" k "_" (p2 + 1) "_" (p1 + 1)
            printf "@%s/1\n%s\n+\n%s\n", name, substr(seq, p1 + 1, 100), q > o1
            printf "@%s/2\n%s\n+\n%s\n", name, rc, q > o2
        }
    }
}' < /dev/null || fail "could not write the fixture"

"$BIN" index ref.fa > index.log 2>&1 || {
    tail -5 index.log >&2
    fail "bwa-mem3 index failed"
}

# Not vacuous: no read 2 seeds on its own; each file holds 24 * $2 records.
for f in r2:2 z2:1; do
    fq=${f%%:*}
    n=$((24 * ${f#*:}))
    "$BIN" mem -t 1 ref.fa "$fq.fq" > "se_$fq.sam" 2> "se_$fq.err" || fail "single-end run on $fq.fq failed"
    awk -F '\t' -v want="$n" '
        /^@/ { next }
        { n++ }
        int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 && int($2 / 4) % 2 == 0 { m++ }
        END { exit (m > 0 || n != want) }' "se_$fq.sam" \
        || fail "$fq.fq: a read 2 maps single-end, or not $n records, so the fixture does not force mate rescue"
done

# Run one leg: $1 mode, $2 -t, $3 -I, $4 read-1 file, $5 read-2 file, $6 classes
# expected (24 read 2s each), $7 1 to require MAPQ 60 and XS < AS. Writes
# pe_<tag>.sam without @PG; every read 2 primary must be mapped, on the reverse
# strand, at the POS in its name, as 100M, with its mate (read 1) on the same
# contig at read 1's POS.
run_leg() {
    local mode=$1 t=$2 ins=$3 fq1=$4 fq2=$5 classes=$6 zone=$7 out bad
    local compat=()
    [ "$mode" = default ] || compat=(--compat "$mode")
    out="pe_${classes}_${mode}_t$t"
    "$BIN" mem ${compat[@]+"${compat[@]}"} -t "$t" -I "$ins" ref.fa "$fq1" "$fq2" > "$out.raw" 2> "$out.err" \
        || {
            tail -5 "$out.err" >&2
            fail "$classes $mode -t $t: bwa-mem3 mem failed"
        }
    grep -v '^@PG' "$out.raw" > "$out.sam" || fail "$classes $mode -t $t: no output"
    bad=$(awk -F '\t' -v classes="$classes" -v zone="$zone" '
        /^@/ { next }
        int($2 / 128) % 2 == 1 && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
            n[substr($1, 1, 1)]++
            split($1, f, "_")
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
            for (i = 1; i <= length(classes); i++) {
                c = substr(classes, i, 1)
                if (n[c] != 24) print "missing read-2 primaries: " c "=" n[c] + 0
            }
        }' "$out.sam")
    [ -z "$bad" ] || {
        printf '%s\n' "$bad" | head -10 >&2
        fail "$classes $mode -t $t: mate rescue missed, misplaced or misscored read 2 (above)"
    }
}

for mode in default bwa-mem bwa-mem2; do
    # Leg 1: ~34.1 kb windows, past the row limit.
    for t in 1 4; do
        run_leg "$mode" "$t" 20000,6000,34000,1 r1.fq r2.fq ls 0
    done
    cmp -s "pe_ls_${mode}_t1.sam" "pe_ls_${mode}_t4.sam" || fail "$mode: -t 4 output differs from -t 1"
    # Leg 2: 32767-row windows whose best hit ends within val rows of row 32767.
    run_leg "$mode" 1 20000,6000,32668,1 z1.fq z2.fq z 1
done

completed=1
echo "PASS: mate rescue scores windows past the kernels' row limit and score2 zone (default, --compat=bwa-mem, --compat=bwa-mem2; -t 1 == -t 4)"
