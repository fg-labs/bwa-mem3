#!/usr/bin/env bash
# test/regression/rescue_max_window.sh
#
# Regression for `mem --max-rescue-window N` (follow-up to fg-labs/bwa-mem3#810):
# a mate-rescue job whose reference window, the orientation's insert-size range
# plus the mate's length before clipping, is longer than N is dropped as if its
# SW had found nothing. Insert-size inference and the proper-pair bounds do not
# change; pairing, flags and MAPQ can, wherever the dropped region would have
# been used (on this fixture only the dropped rescues' own pairs change). Unset
# or 0 means no cap.
#
# Fixture (generated from a seeded Park-Miller stream, the same under every
# awk): one 200 kb contig, 100 bp reads except where noted.
#   f_*  60 FR pairs, both ends exact, inserts 250..350
#   r_*  60 RF pairs, both ends exact, inserts 1,000..9,800
#   fs_* 24 FR pairs, inserts 300..346, read 2 with a mismatch every 12th base
#   rl_* 24 RF pairs, inserts 4,000..5,150, read 2 likewise mutated and 110 bp
#   rc_* 24 RF pairs like rl, but read 1 at 4,500..18,300 (fixed), so the RF
#        window runs off the contig start and is clipped to at most 18.4 kb
# The f and r pairs give an FR range a few hundred bases wide and an RF range
# about 20 kb wide (as in #810, a wide RF range from inference), so an FR rescue
# window is a few hundred bases and an RF window about 20 kb. The mutated read 2s
# have no 19-mer seed, so each places only by rescue from read 1: fs in an FR
# window, rl and rc in an RF window. W is the RF window length for a 110 bp mate,
# read from the RF proper-pair bounds the run reports. The rc windows are shorter
# than W - 1 only after clipping, so dropping them shows the length is taken
# before the clip; the 110 bp mates make W 10 bases longer than the RF window of
# a 100 bp mate, so dropping rl at W - 1 while keeping the other RF windows shows
# the length is the mate's, not the anchor's.
#
# Asserts:
#   - Off: no option and --max-rescue-window 0 give the same output (@PG
#     excluded), by default and under --compat=bwa-mem and --compat=bwa-mem2,
#     and every fs, rl and rc read 2 is rescued to its true position.
#   - N = W - 1 (below the rl and rc windows, above the FR ones and the RF
#     windows of 100 bp mates): every rl and rc read 2 is unmapped and its read
#     1 still mapped where it was, every other record (fs included) is
#     byte-identical to the run without the option, and the reported
#     insert-size bounds are unchanged.
#     The same at -t 4 (identical to -t 1) and with interleaved input (-p),
#     and against their own uncapped runs under --rescue-kmer=6 and --meth
#     (whose RF window W is read from its own run).
#   - N = W (a window exactly N long is kept) and N = 1,000,000: identical to off.
#   - Counted exactly: with BWA3_RESCUE_PRUNE_STATS=1 the [RESCUE_PRUNE] line's
#     window_drops is 48 (one RF SW per rl and rc pair) at N = W - 1, by default,
#     under --rescue-kmer, --meth and --compat-allow-divergent; 192 (every RF
#     SW, those of 100 bp mates included) at N = W - 11; and 0 at N = W and
#     off. The post-rescue dedup passes (dedup_run + dedup_skip) at N = W - 1
#     equal the uncapped run's: a dropped job is a failed attempt, not a
#     skipped orientation.
#   - --compat refuses a nonzero N, --compat-allow-divergent lets it through
#     with the same drops, and @PG CL records the option.
#   - Malformed and out-of-range values are refused with an ERROR: line.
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
        [[ $failed == 1 ]] || echo "FAIL: rescue_max_window.sh stopped before its last check (status $rc)" >&2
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

# The fixture (see the header). Read names carry the expected 1-based POS of read
# 2 and of read 1: <class>_<k>_<pos2>_<pos1>. Read 2 is always the reverse
# complement of its fragment, upstream of read 1 (RF) or downstream (FR).
awk -v ref=ref.fa -v r1=r1.fq -v r2=r2.fq -v il=il.fq '
# Park-Miller (as in test/fixtures/make_long_reads.awk), exact in awk doubles:
# the fixture is byte-identical under every awk, whose rand() streams differ.
# Reverse complements are done here rather than with dna_revcomp
# (test/framework/dna.sh), which costs a process per read.
function rnd() { X = (X * 16807) % 2147483647; return X / 2147483647 }
BEGIN {
    X = 8102
    split("A C G T", B, " ")
    comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"
    sub_["A"] = "C"; sub_["C"] = "G"; sub_["G"] = "T"; sub_["T"] = "A"
    L = 200000
    seq = ""
    for (i = 0; i < L; i++) seq = seq B[int(rnd() * 4) + 1]
    print ">c1" > ref
    for (i = 1; i <= L; i += 60) print substr(seq, i, 60) > ref
    q = ""
    for (i = 0; i < 100; i++) q = q "I"
    # class, pairs, RF (1) or FR (0), first insert, insert step (0 = random in [first, first + span)), span,
    # mutate, read 2 length, read 1 start (0 = random in the middle of the contig, else this plus 600k)
    nc = split("f:60:0:250:0:100:0:100:0 r:60:1:1000:0:8800:0:100:0 fs:24:0:300:2:0:1:100:0 rl:24:1:4000:50:0:1:110:0 rc:24:1:4000:20:0:1:110:4500", C, " ")
    for (c = 1; c <= nc; c++) {
        split(C[c], kv, ":")
        l2 = kv[8] + 0
        q2 = substr(q q, 1, l2)
        for (k = 0; k < kv[2] + 0; k++) {
            ins = kv[4] + (kv[5] + 0 > 0 ? kv[5] * k : int(rnd() * kv[6]))
            p1 = kv[9] + 0 ? kv[9] + 600 * k : 20000 + int(rnd() * (L - 40000))   # 0-based start of read 1 (forward)
            p2 = kv[3] + 0 ? p1 - ins : p1 + ins - l2          # 0-based start of read 2 (reverse)
            frag = substr(seq, p2 + 1, l2)
            mut = ""
            for (i = 1; i <= l2; i++) {
                b = substr(frag, i, 1)
                mut = mut ((kv[7] + 0) && i % 12 == 6 ? sub_[b] : b)
            }
            rc = ""
            for (i = l2; i >= 1; i--) rc = rc comp[substr(mut, i, 1)]
            name = kv[1] "_" k "_" (p2 + 1) "_" (p1 + 1)
            printf "@%s/1\n%s\n+\n%s\n", name, substr(seq, p1 + 1, 100), q > r1
            printf "@%s/2\n%s\n+\n%s\n", name, rc, q2 > r2
            printf "@%s/1\n%s\n+\n%s\n@%s/2\n%s\n+\n%s\n", name, substr(seq, p1 + 1, 100), q, name, rc, q2 > il
        }
    }
}' < /dev/null || fail "could not write the fixture"

"$BIN" index ref.fa > index.log 2>&1 || {
    tail -5 index.log >&2
    fail "bwa-mem3 index failed"
}
# Not vacuous: no mutated read 2 maps on its own, so each placement is a rescue.
"$BIN" mem -t 1 ref.fa r2.fq > se.sam 2> se.err || fail "single-end run failed"
awk -F '\t' '
    /^@/ { next }
    $1 ~ /^(fs|rl|rc)_/ { n++; if (int($2 / 4) % 2 == 0) m++ }
    END { exit (m > 0 || n != 72) }' se.sam \
    || fail "a mutated read 2 maps single-end, or the record count is wrong, so the fixture does not force mate rescue"

# run_mem <out> <threads> <mem args> [VAR=value...]: aligns r1.fq/r2.fq (or il.fq
# with -p in <mem args>) against $MEM_REF into <out>.sam (@PG removed; the full output in
# <out>.raw), stderr in <out>.err. <mem args> is one space-separated word list.
run_mem() {
    local out=$1 t=$2 args=$3
    shift 3
    local inputs=(r1.fq r2.fq)
    case " $args " in *" -p "*) inputs=(il.fq) ;; esac
    # shellcheck disable=SC2086 # $args is a word list
    env "$@" "$BIN" mem -t "$t" $args "$MEM_REF" "${inputs[@]}" > "$out.raw" 2> "$out.err" || {
        tail -5 "$out.err" >&2
        fail "$out: bwa-mem3 mem failed ($args)"
    }
    grep -v '^@PG' "$out.raw" > "$out.sam" || fail "$out: no output"
}

MEM_REF=ref.fa

# pestat_bounds <err>: every orientation's proper-pair bounds the run reported,
# one "<orientation> <low> <high>" line each.
pestat_bounds() {
    awk '
        /analyzing insert size distribution for orientation/ {
            o = $NF; sub(/\.\.\.$/, "", o)
        }
        /low and high boundaries for proper pairs/ {
            s = $0; sub(/.*\(/, "", s); sub(/\).*/, "", s); gsub(/ /, "", s)
            split(s, v, ",")
            print o, v[1], v[2]
        }' "$1"
}

# check_rescued <sam> <class>...: every read 2 of each class has a mapped primary
# record on the reverse strand at the POS in its name, 24 per class.
check_rescued() {
    local sam=$1
    shift
    local bad
    bad=$(awk -F '\t' -v classes="$*" '
        /^@/ { next }
        int($2 / 128) % 2 == 1 && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
            split($1, f, "_")
            if (index(" " classes " ", " " f[1] " ") == 0) next
            n[f[1]]++
            if (int($2 / 4) % 2 == 1 || int($2 / 16) % 2 == 0 || $3 != "c1" || $4 != f[3]) print $1, $2, $3, $4
        }
        END {
            nc = split(classes, C, " ")
            for (c = 1; c <= nc; c++) if (n[C[c]] != 24) print "read-2 primaries of " C[c] ": " n[C[c]] + 0
        }' "$sam")
    [ -z "$bad" ] || {
        printf '%s\n' "$bad" | head -10 >&2
        fail "$sam: a read 2 was not rescued to its true position (above)"
    }
}

# check_dropped <capped sam> <uncapped sam>: every rl and rc read 2 is unmapped
# in the capped run, with its read 1 still mapped forward at its true position
# and flagged mate-unmapped, and every record outside the rl and rc pairs is
# byte-identical to the uncapped run's.
check_dropped() {
    local capped=$1 off=$2 bad
    bad=$(awk -F '\t' '
        /^@/ { next }
        $1 ~ /^(rl|rc)_/ && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
            split($1, f, "_")
            if (int($2 / 128) % 2 == 1) {
                n2[f[1]]++
                if (int($2 / 4) % 2 == 0) print $1, $2, $3, $4
            } else {
                n1[f[1]]++
                if (int($2 / 4) % 2 == 1 || int($2 / 16) % 2 == 1 || int($2 / 8) % 2 == 0 || $3 != "c1" || $4 != f[4])
                    print "read 1:", $1, $2, $3, $4
            }
        }
        END {
            if (n2["rl"] != 24 || n2["rc"] != 24) print "read-2 primaries: rl " n2["rl"] + 0 ", rc " n2["rc"] + 0
            if (n1["rl"] != 24 || n1["rc"] != 24) print "read-1 primaries: rl " n1["rl"] + 0 ", rc " n1["rc"] + 0
        }' "$capped")
    [ -z "$bad" ] || {
        printf '%s\n' "$bad" | head -10 >&2
        fail "$capped: an rl or rc read 2 was still rescued over a window longer than the cap, or its read 1 moved (above)"
    }
    grep -Ev '^(rl|rc)_' "$capped" > "$capped.rest"
    grep -Ev '^(rl|rc)_' "$off" > "$off.rest"
    cmp -s "$capped.rest" "$off.rest" || {
        diff "$off.rest" "$capped.rest" | head -10 >&2
        fail "$capped: a record outside the dropped rescues differs from the run without the cap (above)"
    }
}

# window_drops <err>: the window_drops counter of a run's [RESCUE_PRUNE] line
# (empty when the line is missing).
window_drops() { sed -n 's/^\[RESCUE_PRUNE\] .*window_drops=\([0-9]*\).*/\1/p' "$1"; }

# dedup_passes <err>: the post-rescue dedup passes of a run, run plus skipped
# (dedup_run + dedup_skip of its [RESCUE_PRUNE] line; empty when missing).
dedup_passes() {
    sed -n 's/^\[RESCUE_PRUNE\] .*dedup_run=\([0-9]*\) dedup_skip=\([0-9]*\) .*/\1 \2/p' "$1" \
        | awk '{ print $1 + $2 }'
}

# expect_drops <err> <count> <label>: the run dropped exactly <count> rescue SWs.
expect_drops() {
    local got
    got=$(window_drops "$1")
    [ "${got:-missing}" = "$2" ] || fail "$3: window_drops is ${got:-missing}, expected exactly $2"
}

# One RF SW per rl and rc pair is over a cap of W - 1: read 1 is the only anchor
# of a pair whose read 2 has no seed, and no other window is that long.
DROPS_RL_RC=48

# --- Off, and the fixture's windows. ---------------------------------------------
for mode in default bwa-mem bwa-mem2; do
    compat=""
    [ "$mode" = default ] || compat="--compat $mode"
    run_mem "off_$mode" 1 "$compat"
    run_mem "zero_$mode" 1 "$compat --max-rescue-window 0"
    cmp -s "off_$mode.sam" "zero_$mode.sam" || fail "$mode: --max-rescue-window 0 changes the output"
    check_rescued "off_$mode.sam" fs rl rc
done
pestat_bounds off_default.err > bounds_off.txt
rf_low=$(awk '$1 == "RF" { print $2 }' bounds_off.txt)
rf_high=$(awk '$1 == "RF" { print $3 }' bounds_off.txt)
fr_low=$(awk '$1 == "FR" { print $2 }' bounds_off.txt)
fr_high=$(awk '$1 == "FR" { print $3 }' bounds_off.txt)
[ -n "$rf_low" ] && [ -n "$rf_high" ] && [ -n "$fr_low" ] && [ -n "$fr_high" ] \
    || fail "the run did not report FR and RF proper-pair bounds (fixture inference failed)"
# The RF window of a 110 bp mate (rl, rc); a 100 bp mate's is W - 10.
W=$((rf_high - rf_low + 110))
fr_w=$((fr_high - fr_low + 100))
[ "$fr_w" -lt $((W - 1)) ] || fail "FR windows ($fr_w) are not shorter than the RF ones ($W); the fixture does not separate them"
[ "$W" -gt 18500 ] || fail "RF windows ($W) are not longer than the clipped rc windows (at most 18,400 bp), so rc cannot show the length is taken before clipping"

# --- A cap below the RF windows. -------------------------------------------------
N=$((W - 1))
run_mem "cap" 1 "--max-rescue-window $N"
check_dropped cap.sam off_default.sam
check_rescued cap.sam fs
pestat_bounds cap.err > bounds_cap.txt
cmp -s bounds_off.txt bounds_cap.txt || fail "the cap changed the inferred proper-pair bounds"
grep -q "^@PG.*CL:.*--max-rescue-window $N" cap.raw || fail "@PG CL does not record --max-rescue-window $N"
run_mem "cap_t4" 4 "--max-rescue-window $N"
cmp -s cap.sam cap_t4.sam || fail "the capped run differs at -t 4 from -t 1"
run_mem "cap_p" 1 "-p --max-rescue-window $N"
cmp -s cap.sam cap_p.sam || fail "the capped run differs with interleaved input (-p)"

# --- The cap on the --rescue-kmer and --meth rescue paths. -------------------------
# --rescue-kmer narrows a window only after the cap has passed it (the cap reads
# the unnarrowed window), and --meth stages its own rescue jobs; both must drop
# exactly the RF rescues too.
run_mem "kmer_off" 1 "--rescue-kmer=6"
check_rescued kmer_off.sam fs rl rc
run_mem "kmer_cap" 1 "--rescue-kmer=6 --max-rescue-window $N" BWA3_RESCUE_PRUNE_STATS=1
check_dropped kmer_cap.sam kmer_off.sam
expect_drops kmer_cap.err "$DROPS_RL_RC" "--rescue-kmer=6 at N = $N"
mkdir meth
cp ref.fa meth/ref.fa
"$BIN" index --meth meth/ref.fa > meth/index.log 2>&1 || {
    tail -5 meth/index.log >&2
    fail "bwa-mem3 index --meth failed"
}
MEM_REF=meth/ref.fa
run_mem "meth_off" 1 "--meth"
check_rescued meth_off.sam fs rl rc
pestat_bounds meth_off.err > bounds_meth.txt
meth_w=$(awk '$1 == "RF" { print $3 - $2 + 110 }' bounds_meth.txt)
[ -n "$meth_w" ] || fail "--meth: the run did not report RF proper-pair bounds"
run_mem "meth_cap" 1 "--meth --max-rescue-window $((meth_w - 1))" BWA3_RESCUE_PRUNE_STATS=1
check_dropped meth_cap.sam meth_off.sam
expect_drops meth_cap.err "$DROPS_RL_RC" "--meth at N = $((meth_w - 1))"
run_mem "meth_fit" 1 "--meth --max-rescue-window $meth_w"
cmp -s meth_off.sam meth_fit.sam || fail "--meth --max-rescue-window $meth_w (windows fit) changes the output"
MEM_REF=ref.fa

# --- A cap the windows fit in. ---------------------------------------------------
for n in "$W" 1000000; do
    run_mem "fit_$n" 1 "--max-rescue-window $n"
    cmp -s off_default.sam "fit_$n.sam" || fail "--max-rescue-window $n (windows of $W fit) changes the output"
done

# --- Non-vacuity: the dropped jobs are counted. ----------------------------------
run_mem "st_off" 1 "" BWA3_RESCUE_PRUNE_STATS=1
run_mem "st_cap" 1 "--max-rescue-window $N" BWA3_RESCUE_PRUNE_STATS=1
run_mem "st_fit" 1 "--max-rescue-window $W" BWA3_RESCUE_PRUNE_STATS=1
d_off=$(window_drops st_off.err)
d_cap=$(window_drops st_cap.err)
d_fit=$(window_drops st_fit.err)
[ -n "$d_off" ] && [ -n "$d_cap" ] && [ -n "$d_fit" ] \
    || fail "a [RESCUE_PRUNE] line with window_drops is missing (off '${d_off}', cap '${d_cap}', fit '${d_fit}')"
[ "$d_off" -eq 0 ] && [ "$d_fit" -eq 0 ] || fail "jobs dropped without a cap ($d_off) or with windows that fit ($d_fit)"
expect_drops st_cap.err "$DROPS_RL_RC" "N = $N"
cmp -s cap.sam st_cap.sam || fail "BWA3_RESCUE_PRUNE_STATS=1 changes the capped output"
# A dropped job is a failed attempt: its orientation's post-rescue dedup pass
# still runs (or is skipped as a no-op) exactly as in the uncapped run.
p_off=$(dedup_passes st_off.err)
p_cap=$(dedup_passes st_cap.err)
[ -n "$p_off" ] && [ "$p_off" -gt 0 ] && [ "$p_off" = "${p_cap:-missing}" ] \
    || fail "post-rescue dedup passes: ${p_off:-missing} uncapped, ${p_cap:-missing} at N = $N; a dropped job must still reach its dedup pass"
# Below the RF window of a 100 bp mate every RF SW is over the cap: one per f
# anchor (both ends, 120), per fs read 1 (24, read 2 has no seed) and per rl
# and rc read 1 (48). The r pairs are already RF-paired and skip RF rescue.
run_mem "st_all" 1 "--max-rescue-window $((W - 11))" BWA3_RESCUE_PRUNE_STATS=1
expect_drops st_all.err 192 "N = $((W - 11)) (below every RF window)"

# --- --compat. ---------------------------------------------------------------------
for mode in bwa-mem bwa-mem2; do
    if "$BIN" mem --compat "$mode" --max-rescue-window "$N" ref.fa r1.fq r2.fq > compat_refused.sam 2> compat_refused.err; then
        fail "--compat=$mode accepted --max-rescue-window $N"
    fi
    grep -q -- "--max-rescue-window" compat_refused.err || fail "--compat=$mode refusal does not name --max-rescue-window"
    run_mem "compat_div_$mode" 1 "--compat $mode --compat-allow-divergent --max-rescue-window $N" BWA3_RESCUE_PRUNE_STATS=1
    check_dropped "compat_div_$mode.sam" "off_$mode.sam"
    expect_drops "compat_div_$mode.err" "$DROPS_RL_RC" "--compat=$mode --compat-allow-divergent"
done

# --- Bad values. -------------------------------------------------------------------
for v in -1 abc 1.5 "" 12x 2147483648 99999999999999999999; do
    if "$BIN" mem --max-rescue-window "$v" ref.fa r1.fq r2.fq > bad.sam 2> bad.err; then
        fail "--max-rescue-window '$v' was accepted"
    fi
    grep -q "^ERROR: --max-rescue-window requires an integer" bad.err \
        || fail "--max-rescue-window '$v' was refused without the ERROR: line"
done

completed=1
echo "PASS: --max-rescue-window drops rescue windows longer than N (RF windows of $W bp dropped at $N; FR rescues, bounds and the rest of this fixture byte-identical; exact window_drops and dedup passes; = $W and off identical; -t 4, -p, --rescue-kmer, --meth, --compat refusal, bad values)"
