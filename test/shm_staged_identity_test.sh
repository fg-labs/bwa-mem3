#!/usr/bin/env bash
# Regression: a staged segment is found by the basename of the index prefix
# alone, so `mem` must not attach a segment that holds another index than the
# files at its prefix, and `shm` must not report such a prefix as already
# staged. Every index here is named idt.fa, in its own directory.
#
# With S staged (two contigs, c1 and c2):
#
#   S  the staged reference                       -> attaches
#   C  an identical copy of S's index files       -> attaches
#   S  after `touch` of every index file          -> attaches
#   M  a directory with no index files            -> attaches (nothing to compare)
#   U  a copy whose .ann cannot be read           -> attaches (not compared)
#   R  a copy rewritten by `re-sa -u 5`           -> attaches (SA rate only)
#   Q  a copy rewritten by `re-sa -u 1`           -> attaches (file denser than
#                                                    the segment)
#   G  S with 100 bases inserted in c1            -> declined (other length)
#   P  S with 20 substitutions in c1              -> declined (base counts)
#   T  S with one base of c1 complemented         -> declined (SA samples only:
#                                                    same length, counts,
#                                                    sentinel row and contigs)
#   B  S's bases, split into c1 and c2 100 bases
#      further on                                 -> declined (contig length;
#                                                    same .bwt.2bit.64)
#   J  S's bases as one contig                    -> declined (contig count;
#                                                    same .bwt.2bit.64)
#   H  S with an N run in c1, no .bwt.2bit.64     -> not attached (N runs), and
#                                                    the run fails on the file
#   Y  W (S with an N run, staged as idh.fa) with
#      the run moved, no .bwt.2bit.64             -> not attached (N run place)
#   N  S with c2 renamed c2x                      -> declined (contig name)
#   D  S with a description on c1                 -> declined (description;
#                                                    run with -V, which writes it)
#   TQ T rewritten by `re-sa -u 1`                -> declined (SA samples, file
#                                                    denser than the segment)
#   A  S's index plus an .alt naming c2           -> declined (ALT flag)
#   X  a copy with .bwt.2bit.64 cut short         -> not attached, and the run
#                                                    fails on the file; `shm`
#                                                    of it fails
#   K  a copy whose .bwt.2bit.64 lost the last
#      byte of its SA-rate tag                    -> as X
#   O  a copy whose .bwt.2bit.64 has a base
#      count of INT64_MAX                         -> as X (count out of range)
#
# Then with A staged by `shm -u 1` (ALT contig c2, SA samples denser than the
# files'):
#
#   A  the staged index                           -> attaches
#   S  the same index without the .alt            -> declined (ALT flag)
#   T                                             -> declined (SA samples)
#   L  A's index with its .alt unreadable         -> attaches (ALT flags not
#                                                    compared)
#
# A declined run must warn, say why, and write the records of its own disk
# run; an attached run must write the staged index's. `shm` of a declined
# prefix fails. The same holds for a `--meth` seed segment (Sm staged, Gm
# declined).

set -euo pipefail
cd "$(dirname "$0")/.."

BIN=${BIN:-./bwa-mem3}

if [[ ! -x "$BIN" ]]; then
    echo "FAIL: $BIN not built. Run 'make -j4' first." >&2
    exit 2
fi

# `shm -d` drops every index staged on the host. Refuse (SKIP) unless the
# registry is empty or holds only the basenames this test stages.
# shellcheck source=test/framework/shm_registry_guard.sh
source test/framework/shm_registry_guard.sh
# shellcheck source=test/framework/shm_test_helpers.sh
source test/framework/shm_test_helpers.sh
shm_registry_guard "$BIN" shm_staged_identity_test idt.fa idt.fa.meth idh.fa

WORK=$(mktemp -d -t shm_staged_identity.XXXXXX)
trap 'shm_test_exit_cleanup "$?"' EXIT
shm_test_destroy "setup"

fail() {
    echo "FAIL: $1" >&2
    if [[ $# -gt 1 && -f "$2" ]]; then
        tail -20 "$2" >&2
    fi
    exit 1
}

# write_ref <out.fa> <mode>: the reference of a case. Every mode starts from
# the same c1 (12 kb) and c2 (8 kb), drawn from a generator written out here
# so that every awk gives the same bases (rand() differs between them, and
# case T depends on the bases).
write_ref() {
    awk -v mode="$2" '
    function base() {
        x = (x * 69069 + 1) % 4294967296
        return substr("ACGT", int(x / 16777216) % 4 + 1, 1)
    }
    BEGIN {
        x = 933
        for (i = 0; i < 20000; i++) s = s base()
        split1 = 12000
        n2 = "c2"
        d1 = ""
        if (mode == "grown") {
            ins = ""
            for (i = 0; i < 25; i++) ins = ins "GATC"
            s = substr(s, 1, 6000) ins substr(s, 6001)
            split1 += 100
        } else if (mode == "snp") {
            for (i = 1; i <= 20; i++) {
                p = i * 500
                b = substr(s, p, 1)
                s = substr(s, 1, p - 1) (b == "A" ? "C" : "A") substr(s, p + 1)
            }
        } else if (mode == "complemented") {
            p = 7000
            b = substr(s, p, 1)
            s = substr(s, 1, p - 1) substr("TGCA", index("ACGT", b), 1) substr(s, p + 1)
        } else if (mode == "resplit") {
            split1 += 100
        } else if (mode == "renamed") {
            n2 = "c2x"
        } else if (mode == "described") {
            d1 = " build=2"
        } else if (mode == "holed" || mode == "moved") {
            h = ""
            for (i = 0; i < 50; i++) h = h "N"
            p = mode == "holed" ? 3000 : 5000
            s = substr(s, 1, p) h substr(s, p + 51)
        }
        if (mode == "joined") {
            print ">c1"
            for (i = 1; i <= length(s); i += 60) print substr(s, i, 60)
            exit
        }
        c1 = substr(s, 1, split1)
        c2 = substr(s, split1 + 1)
        print ">c1" d1
        for (i = 1; i <= length(c1); i += 60) print substr(c1, i, 60)
        print ">" n2
        for (i = 1; i <= length(c2); i += 60) print substr(c2, i, 60)
    }' > "$1"
}

for d in S G P T B J H W Y N D A M C U R Q TQ X K O L Sm Gm; do mkdir -p "$WORK/$d"; done
write_ref "$WORK/S/idt.fa" base
write_ref "$WORK/G/idt.fa" grown
write_ref "$WORK/P/idt.fa" snp
write_ref "$WORK/T/idt.fa" complemented
write_ref "$WORK/B/idt.fa" resplit
write_ref "$WORK/J/idt.fa" joined
write_ref "$WORK/H/idt.fa" holed
write_ref "$WORK/W/idh.fa" holed
write_ref "$WORK/Y/idh.fa" moved
write_ref "$WORK/N/idt.fa" renamed
write_ref "$WORK/D/idt.fa" described
write_ref "$WORK/Sm/idt.fa" base
write_ref "$WORK/Gm/idt.fa" grown
for d in W Y; do
    "$BIN" index "$WORK/$d/idh.fa" > "$WORK/$d/index.log" 2>&1 \
        || fail "setup: index of $d failed" "$WORK/$d/index.log"
done
for d in S G P T B J H N D; do
    "$BIN" index "$WORK/$d/idt.fa" > "$WORK/$d/index.log" 2>&1 \
        || fail "index of $d failed" "$WORK/$d/index.log"
done
for d in Sm Gm; do
    "$BIN" index --meth "$WORK/$d/idt.fa" > "$WORK/$d/index.log" 2>&1 \
        || fail "index --meth of $d failed" "$WORK/$d/index.log"
done
for d in C A U R Q X K O; do cp "$WORK"/S/idt.fa.* "$WORK/$d/"; done
cp "$WORK"/T/idt.fa.* "$WORK/TQ/"
printf 'c2\n' > "$WORK/A/idt.fa.alt"
cp "$WORK"/A/idt.fa.* "$WORK/L/"
"$BIN" re-sa -u 5 "$WORK/R/idt.fa" > "$WORK/R/re-sa.log" 2>&1 \
    || fail "re-sa of R failed" "$WORK/R/re-sa.log"
if cmp -s "$WORK/S/idt.fa.bwt.2bit.64" "$WORK/R/idt.fa.bwt.2bit.64"; then
    fail "setup: re-sa left R's .bwt.2bit.64 as S's"
fi
for d in Q TQ; do
    "$BIN" re-sa -u 1 "$WORK/$d/idt.fa" > "$WORK/$d/re-sa.log" 2>&1 \
        || fail "re-sa of $d failed" "$WORK/$d/re-sa.log"
done
if cmp -s "$WORK/S/idt.fa.bwt.2bit.64" "$WORK/Q/idt.fa.bwt.2bit.64"; then
    fail "setup: re-sa left Q's .bwt.2bit.64 as S's"
fi
head -c 40 "$WORK/S/idt.fa.bwt.2bit.64" > "$WORK/X/idt.fa.bwt.2bit.64"
# K: the last byte of the trailing SA-rate tag gone. O: count[0] (bytes 8-15)
# set to INT64_MAX, which the +1 the staged counts carry would overflow.
bwt_bytes=$(wc -c < "$WORK/S/idt.fa.bwt.2bit.64")
head -c $((bwt_bytes - 1)) "$WORK/S/idt.fa.bwt.2bit.64" > "$WORK/K/idt.fa.bwt.2bit.64"
printf '\377\377\377\377\377\377\377\177' \
    | dd of="$WORK/O/idt.fa.bwt.2bit.64" bs=1 seek=8 conv=notrunc 2> /dev/null

# T must be a change that only the SA samples show: S's .ann and .amb, and its
# .bwt.2bit.64 header (the length and base counts) and sentinel row (the 16
# bytes before the trailing SA rate).
for ext in ann amb; do
    cmp -s "$WORK/S/idt.fa.$ext" "$WORK/T/idt.fa.$ext" || fail "setup: T's .$ext is not S's"
done
scalars() {
    head -c 48 "$1" | od -An -tx1
    tail -c 16 "$1" | od -An -tx1
}
if [[ "$(scalars "$WORK/S/idt.fa.bwt.2bit.64")" != "$(scalars "$WORK/T/idt.fa.bwt.2bit.64")" ]]; then
    fail "setup: T's length, base counts or sentinel row are not S's"
fi
if cmp -s "$WORK/S/idt.fa.pac" "$WORK/T/idt.fa.pac"; then
    fail "setup: T's .pac is S's"
fi
# B and J must differ from S in their contig tables alone.
for d in B J; do
    cmp -s "$WORK/S/idt.fa.bwt.2bit.64" "$WORK/$d/idt.fa.bwt.2bit.64" \
        || fail "setup: $d's .bwt.2bit.64 is not S's"
done

# 60 reads of 100 bp from S, starting in c1 past the insertion of G, over the
# base T complements, and ending in c2.
awk 'NR > 1 && !/^>/ { s = s $0 } END {
    for (i = 0; i < 60; i++) {
        p = 6200 + i * 100
        print ">r" i; print substr(s, p, 100)
    }
}' "$WORK/S/idt.fa" > "$WORK/reads.fa"

# run <tag> <prefix> [mem options...]: align, keeping records without @PG and
# stderr.
run() {
    local tag=$1 prefix=$2
    shift 2
    "$BIN" mem "$@" "$prefix" "$WORK/reads.fa" 2> "$WORK/$tag.err" \
        | grep -v '^@PG' > "$WORK/$tag.sam" || fail "$tag: mem failed" "$WORK/$tag.err"
}

# Disk runs, before anything is staged.
for d in S G P T B J N A R Q TQ; do run "$d.disk" "$WORK/$d/idt.fa"; done
run D.disk "$WORK/D/idt.fa" -V
run Sm.disk "$WORK/Sm/idt.fa" --meth
run Gm.disk "$WORK/Gm/idt.fa" --meth
for d in G T B J D; do
    if cmp -s "$WORK/S.disk.sam" "$WORK/$d.disk.sam"; then
        fail "setup: $d's records equal S's, so a wrong attach could not be seen"
    fi
done
for d in R Q; do
    cmp -s "$WORK/S.disk.sam" "$WORK/$d.disk.sam" || fail "setup: re-sa changed $d's records"
done
cmp -s "$WORK/T.disk.sam" "$WORK/TQ.disk.sam" || fail "setup: re-sa changed TQ's records"
# U's .ann and L's .alt are unreadable from here on. Root can still read
# them, so U and L are then skipped rather than passed.
chmod 000 "$WORK/U/idt.fa.ann"
U_UNREADABLE=1
if [[ -r "$WORK/U/idt.fa.ann" ]]; then U_UNREADABLE=0; fi
chmod 000 "$WORK/L/idt.fa.alt"
L_UNREADABLE=1
if [[ -r "$WORK/L/idt.fa.alt" ]]; then L_UNREADABLE=0; fi

"$BIN" shm "$WORK/S/idt.fa" > "$WORK/stage.S.log" 2>&1 || fail "shm of S failed" "$WORK/stage.S.log"
"$BIN" shm --meth "$WORK/Sm/idt.fa" > "$WORK/stage.Sm.log" 2>&1 \
    || fail "shm --meth of Sm failed" "$WORK/stage.Sm.log"

# expect_attached <tag> <prefix> <records> [mem options...]
expect_attached() {
    local tag=$1 prefix=$2 want=$3
    shift 3
    run "$tag" "$prefix" "$@"
    grep -q "attached from shm" "$WORK/$tag.err" || fail "$tag: not attached from shm" "$WORK/$tag.err"
    if grep -q "Not attaching it" "$WORK/$tag.err"; then
        fail "$tag: declined the staged segment" "$WORK/$tag.err"
    fi
    cmp -s "$WORK/$want" "$WORK/$tag.sam" || fail "$tag: records differ from $want"
    echo "ok: $tag attaches"
}

# expect_declined <tag> <prefix> <records> <reason> [mem options...]: the run
# warns with <reason>, writes the records of that prefix's disk run, and `shm`
# of it fails.
expect_declined() {
    local tag=$1 prefix=$2 want=$3 reason=$4
    shift 4
    run "$tag" "$prefix" "$@"
    if grep -q "attached from shm" "$WORK/$tag.err"; then
        fail "$tag: attached another index's segment" "$WORK/$tag.err"
    fi
    grep -q "Not attaching it" "$WORK/$tag.err" || fail "$tag: no warning" "$WORK/$tag.err"
    grep -q -- "$reason" "$WORK/$tag.err" || fail "$tag: warning does not say '$reason'" "$WORK/$tag.err"
    cmp -s "$WORK/$want" "$WORK/$tag.sam" || fail "$tag: records differ from its disk run"
    local meth=()
    if [[ " $* " == *" --meth "* ]]; then meth=(--meth); fi
    if "$BIN" shm "${meth[@]+"${meth[@]}"}" "$prefix" > "$WORK/$tag.stage.log" 2>&1; then
        fail "$tag: shm reported it as staged" "$WORK/$tag.stage.log"
    fi
    grep -q "does not match the index files at that prefix" "$WORK/$tag.stage.log" \
        || fail "$tag: shm did not say why it failed" "$WORK/$tag.stage.log"
    grep -q -- "$reason" "$WORK/$tag.stage.log" \
        || fail "$tag: shm did not say '$reason'" "$WORK/$tag.stage.log"
    echo "ok: $tag declined ($reason)"
}

expect_attached S "$WORK/S/idt.fa" S.disk.sam
expect_attached C "$WORK/C/idt.fa" S.disk.sam
expect_attached M "$WORK/M/idt.fa" S.disk.sam
if ((U_UNREADABLE)); then
    expect_attached U "$WORK/U/idt.fa" S.disk.sam
else
    echo "SKIP: U (the .ann stays readable to this user)"
fi
expect_attached R "$WORK/R/idt.fa" S.disk.sam
expect_attached Q "$WORK/Q/idt.fa" S.disk.sam
touch "$WORK"/S/idt.fa.*
expect_attached S.touched "$WORK/S/idt.fa" S.disk.sam
expect_declined G "$WORK/G/idt.fa" G.disk.sam "indexes 40201 bases and the staged index 40001"
expect_declined P "$WORK/P/idt.fa" P.disk.sam "other base counts or another sentinel row"
expect_declined T "$WORK/T/idt.fa" T.disk.sam "other suffix-array samples"
expect_declined TQ "$WORK/TQ/idt.fa" TQ.disk.sam "other suffix-array samples"
expect_declined B "$WORK/B/idt.fa" B.disk.sam "is 'c1' (12100 bases)"
expect_declined J "$WORK/J/idt.fa" J.disk.sam "describes 1 contigs of 20000 bases and the staged index 2 of 20000"
expect_declined N "$WORK/N/idt.fa" N.disk.sam "is 'c2x' (8000 bases)"
expect_declined D "$WORK/D/idt.fa" D.disk.sam "contig 'c1' has another offset, ambiguous-base count, GI or description" -V
expect_declined A "$WORK/A/idt.fa" A.disk.sam "contig 'c2' is an ALT contig in .*idt.fa.alt and not in the staged index"
expect_attached Sm "$WORK/Sm/idt.fa" Sm.disk.sam --meth
expect_declined Gm "$WORK/Gm/idt.fa" Gm.disk.sam "indexes 80401 bases and the staged index 80001" --meth

# H: a 50-base N run in c1, and no .bwt.2bit.64, so only the contig tables are
# compared: the N run is the only difference. The run then fails on the missing
# file.
rm "$WORK/H/idt.fa.bwt.2bit.64"
if "$BIN" mem "$WORK/H/idt.fa" "$WORK/reads.fa" > "$WORK/H.sam" 2> "$WORK/H.err"; then
    fail "H: mem succeeded without a .bwt.2bit.64" "$WORK/H.err"
fi
if grep -q "attached from shm" "$WORK/H.err"; then
    fail "H: attached the staged index in place of another N run" "$WORK/H.err"
fi
grep -q "hold other ambiguous-base runs" "$WORK/H.err" || fail "H: no warning" "$WORK/H.err"
echo "ok: H not attached"

# Y: the same 50-base N run 2000 bases further on, against W staged as idh.fa,
# and no .bwt.2bit.64: the contig tables agree on every count and differ only
# in where the N run lies.
"$BIN" shm "$WORK/W/idh.fa" > "$WORK/stage.W.log" 2>&1 || fail "shm of W failed" "$WORK/stage.W.log"
rm "$WORK/Y/idh.fa.bwt.2bit.64"
if "$BIN" mem "$WORK/Y/idh.fa" "$WORK/reads.fa" > "$WORK/Y.sam" 2> "$WORK/Y.err"; then
    fail "Y: mem succeeded without a .bwt.2bit.64" "$WORK/Y.err"
fi
if grep -q "attached from shm" "$WORK/Y.err"; then
    fail "Y: attached the staged index in place of a moved N run" "$WORK/Y.err"
fi
grep -q "idh.fa.amb and the staged index hold other ambiguous-base runs" "$WORK/Y.err" \
    || fail "Y: no warning" "$WORK/Y.err"
echo "ok: Y not attached"

# expect_bad_file <tag> <reason> <what>: the damaged .bwt.2bit.64 at <tag> is
# not taken for the staged index's, the run fails on it as a disk load, and
# `shm` of it fails, saying <reason>.
expect_bad_file() {
    local tag=$1 reason=$2 what=$3
    if "$BIN" mem "$WORK/$tag/idt.fa" "$WORK/reads.fa" > "$WORK/$tag.sam" 2> "$WORK/$tag.err"; then
        fail "$tag: mem succeeded on a .bwt.2bit.64 $what" "$WORK/$tag.err"
    fi
    if grep -q "attached from shm" "$WORK/$tag.err"; then
        fail "$tag: attached the staged index in place of a file $what" "$WORK/$tag.err"
    fi
    grep -q -- "$reason" "$WORK/$tag.err" || fail "$tag: no warning" "$WORK/$tag.err"
    if "$BIN" shm "$WORK/$tag/idt.fa" > "$WORK/$tag.stage.log" 2>&1; then
        fail "$tag: shm reported it as staged" "$WORK/$tag.stage.log"
    fi
    grep -q "does not match the index files at that prefix" "$WORK/$tag.stage.log" \
        || fail "$tag: shm did not say why it failed" "$WORK/$tag.stage.log"
    grep -q -- "$reason" "$WORK/$tag.stage.log" \
        || fail "$tag: shm did not say '$reason'" "$WORK/$tag.stage.log"
    echo "ok: $tag not attached"
}
expect_bad_file X "is not a complete FM-index file" "cut short"
expect_bad_file K "is not a complete FM-index file" "missing the last byte of its SA-rate tag"
expect_bad_file O "holds a base count out of range" "with a base count out of range"

# A staged in place of S, with SA samples denser than the files'.
shm_test_destroy "restage"
"$BIN" shm -u 1 "$WORK/A/idt.fa" > "$WORK/stage.A.log" 2>&1 || fail "shm -u 1 of A failed" "$WORK/stage.A.log"
grep -q "stride shift 3 -> 1" "$WORK/stage.A.log" \
    || fail "setup: shm -u 1 did not densify A" "$WORK/stage.A.log"
expect_attached A.staged "$WORK/A/idt.fa" A.disk.sam
expect_declined S.alt "$WORK/S/idt.fa" S.disk.sam "contig 'c2' is an ALT contig in the staged index"
expect_declined T.dense "$WORK/T/idt.fa" T.disk.sam "other suffix-array samples"
if ((L_UNREADABLE)); then
    expect_attached L "$WORK/L/idt.fa" A.disk.sam
else
    echo "SKIP: L (the .alt stays readable to this user)"
fi

# A failed destroy must fail the script; the EXIT trap would only log it.
shm_test_destroy "final cleanup"
echo "PASS: shm_staged_identity_test"
