#!/usr/bin/env bash
# test/regression/valgrind_rescue_smoke.sh
#
# Whole-aligner uninitialized-read smoke: `bwa-mem3 mem` on paired-end phiX
# reads runs clean under valgrind memcheck, with no suppressions file of its
# own (valgrind's default suppressions stay on), through the AVX2 batched kswv
# mate-rescue kernels: the 8-bit kernel's one-row and two-row bodies and the
# 16-bit kernel.
#
# The kswv batch wrappers pad each batch to a whole number of SIMD lanes, and
# the kernel reads idr/idq/h0 from every lane, padded ones included. The pair
# buffer those lanes live in is the aligner's reused, malloc'd per-thread
# buffer, so a padding loop that leaves one of those fields unset reads heap
# bytes nothing ever wrote (#436). Only a whole-aligner run reaches that
# buffer, so isolated kernel tests cannot see it; memcheck reports the read as
# a conditional jump on an uninitialised value inside kswv. Reverting the #436
# fix makes each kswv leg below report 88 errors, in kswv256_u8 (one-row and
# two-row bodies alike) or kswv256_16, with the origin traced to the pair
# buffer's malloc (measured when these legs were added: clang 19.1.7,
# USE_MIMALLOC=0, avx2 tier on an AVX2-only AMD EPYC host, valgrind 3.22.0; the
# one-row leg also on 3.28.1). With the #436 fix reverted, the default_mixed
# leg (below), run by itself, reports 22 errors in kswv256_u8 from its pass-0
# call on the kswv jobs after the banded parents, with the same origin (same
# build and host).
#
# Default rescue sends this fixture's jobs to the exact banded kernels, which
# leaves kswv with empty batches and no padded lanes, so the kswv legs turn
# banding off (BWA3_RESCUE_BAND=0). Each kswv leg then has to show, from the
# rescue statistics, that no job was banded, that the jobs staged for the
# kernels are exactly the jobs the rescue filter passed (none proven to fail or
# reused), all of the leg's kernel width, and that their number is not a
# multiple of the kernel's lane count (32 at 8 bits, 16 at 16 bits), so at
# least one kswv batch had padded lanes. The 8-bit legs pin the two-row sweep
# (BWA3_RESCUE_ROWPAIR) off and on, since its default depends on the CPU
# vendor, which valgrind reports as Intel, and must log that choice (which
# kswv256_u8 does on its first call). The 16-bit leg scores at -A 2 (which
# scales the other costs with it), so every 150 bp mate is a 16-bit job, in a
# run of its own: 16-bit jobs in an 8-bit leg would fill the 8-bit batches'
# padded lanes with written bytes. The default_t2 leg runs the default
# configuration at -t 2 over the whole fixture (several work items, two
# threads) and must show banded rescue parents.
#
# The default_mixed leg runs the default configuration at -t 1 on the mixed
# fixture: the first 256 pairs, with one N in every fourth rescue-only read 2.
# The rescue filter cannot prune a window whose mate holds an N, and on x86 such
# a full window is not banded, so the 8-bit kswv kernel scores it while the
# other rescue jobs run banded where the band plan accepts them. A round's 8-bit
# jobs then hold the banded parents first and the kswv jobs after them, and kswv
# runs on that tail of the pair buffer. The padded-lane property is per round,
# but the statistics are run-wide totals, so the leg must show that the run had
# exactly one rescue round (512 reads are one paired-end SAM work item on x86,
# and its rescue jobs are fewer than the round limit); the totals are then that
# round's counts. In that round it must show banded parents, at least as many
# full windows as there are N mates, every staged job 8-bit (none proven to
# fail or reused), and a kswv job count (the staged jobs less the banded
# parents) that is not a multiple of 32, so the round's kswv batch had padded
# lanes under the default rescue configuration.
#
# Each leg must report zero memcheck errors, and its SAM must be byte-identical
# to a native run of the same command (so the run under valgrind aligned the
# same way and was not, say, cut short).
#
# Fixture (deterministic): 600 FR pairs (150 bp, insert 300-399) sliced from
# the committed phix.fa with a fixed-seed LCG. Every third pair's read 2 has
# one base in eight changed, so it has no 19-mer seed and is placed only by
# mate rescue (200 rescue jobs). The mixed fixture is its first 256 pairs (85
# rescue jobs), except that every twelfth pair's read 2 has base 75 replaced by
# N (21 of the rescue-only mates).
#
# Runs only on an x86_64 build with an avx2 floor, without mimalloc and without
# a sanitizer, on a host that runs the avx2 tier: memcheck has to replace malloc
# to track definedness, and mimalloc's statically linked override defeats that
# (memcheck then reports mismatched-allocator frees in the index loader on every
# run), as does a sanitizer runtime. The batched rescue kernels run only at the
# avx2 and avx512bw tiers, memcheck does not emulate AVX-512, and below an avx2
# floor the build has no rescue filter or banded kernel for the checks to read,
# so the runs force the avx2 tier. Anywhere else the script reports SKIP,
# unless VALGRIND_SMOKE_REQUIRED is set, in which case it FAILs. CI sets it on
# the no-mimalloc row, so the smoke cannot pass as a skip.
#
# Every inherited BWA3_* and BWAMEM3_* variable and VALGRIND_OPTS is cleared
# first, so a caller's setting cannot change the routing a leg checks.
#
# Inputs (env vars):
#   BWA_MEM3                — path to the bwa-mem3 binary under test
#   VALGRIND_PHIX_FA        — path to test/fixtures/phix.fa
#   VALGRIND_WORK_DIR       — parent directory for intermediates; each
#                             invocation works in its own subdirectory, removed
#                             on exit
#   VALGRIND_SMOKE_REQUIRED — optional; when non-empty, a SKIP condition is a
#                             FAIL

set -euo pipefail

completed=0
failed=0
work=""
# Bash 3.2 runs this trap with $? = 0 after a set -u abort, so the completed
# flag, not the exit status alone, decides whether the run stopped early.
on_exit() {
    local rc=$?
    [[ -z $work ]] || rm -rf "$work"
    if [[ $completed != 1 ]]; then
        [[ $failed == 1 ]] || echo "FAIL: valgrind_rescue_smoke.sh stopped before its last check (status $rc)" >&2
        [[ $rc -ne 0 ]] || rc=1
    fi
    exit "$rc"
}
trap on_exit EXIT

fail() {
    failed=1
    echo "FAIL: $*" >&2
    exit 1
}

skip() {
    if [[ -n ${VALGRIND_SMOKE_REQUIRED:-} ]]; then
        fail "VALGRIND_SMOKE_REQUIRED is set but $1"
    fi
    echo "SKIP: $1"
    completed=1
    exit 0
}

for v in BWA_MEM3 VALGRIND_PHIX_FA VALGRIND_WORK_DIR; do
    [[ -n ${!v:-} ]] || fail "$v must be set"
done

# The legs set the routing themselves.
while IFS= read -r v; do
    unset "$v"
done < <(compgen -e | grep -E '^(BWA3_|BWAMEM3_)' || true)
unset VALGRIND_OPTS

if ! command -v valgrind > /dev/null 2>&1; then
    skip "valgrind is not installed"
fi
if [[ $(uname -m) != x86_64 ]]; then
    skip "the host is $(uname -m), not x86_64 (the smoke forces the avx2 tier)"
fi
# Captured before grepping: piping `version` into `grep -q` would turn a crashing
# binary (or a SIGPIPE under pipefail) into a SKIP rather than a FAIL.
if ! version_out="$("$BWA_MEM3" version 2>&1)"; then
    printf '%s\n' "$version_out" >&2
    fail "$BWA_MEM3 version exited nonzero"
fi
if grep -Eq '^mimalloc [0-9]+\.[0-9]+\.[0-9]+ \(active\)$' <<< "$version_out"; then
    skip "$BWA_MEM3 runs on mimalloc, which memcheck cannot track"
fi
floor="$(sed -n 's/^SIMD floor: \([a-z0-9]*\).*/\1/p' <<< "$version_out")"
[[ -n $floor ]] || fail "could not read the SIMD floor from \`$BWA_MEM3 version\`"
if [[ $floor != avx2 ]]; then
    skip "the SIMD floor of $BWA_MEM3 is $floor, not avx2 (memcheck does not emulate AVX-512; below avx2 there is no rescue filter or banded kernel)"
fi
# A sanitizer links its runtime into the binary; its init symbol's name stays in
# the file even when the binary is stripped.
if LC_ALL=C grep -aqE '__(asan|msan)_init' "$BWA_MEM3"; then
    skip "$BWA_MEM3 is built with a sanitizer, whose runtime memcheck cannot run under"
fi
if ! forced_out="$(BWAMEM3_FORCE_TIER=avx2 "$BWA_MEM3" version 2>&1)"; then
    printf '%s\n' "$forced_out" >&2
    fail "BWAMEM3_FORCE_TIER=avx2 $BWA_MEM3 version exited nonzero"
fi
if ! grep -qx 'SIMD runtime: avx2 (BWAMEM3_FORCE_TIER=avx2)' <<< "$forced_out"; then
    skip "this host cannot run the avx2 tier ($(grep '^SIMD runtime:' <<< "$forced_out" || true))"
fi

mkdir -p "$VALGRIND_WORK_DIR"
work="$(mktemp -d "$VALGRIND_WORK_DIR/run.XXXXXX")"

[[ -f $VALGRIND_PHIX_FA && -r $VALGRIND_PHIX_FA ]] || fail "VALGRIND_PHIX_FA ($VALGRIND_PHIX_FA) is not a readable file"
ref="$work/phix.fa"
cp "$VALGRIND_PHIX_FA" "$ref"

# --- Fixture: 600 FR pairs, every third read 2 placeable only by rescue. ---
# base.{1,2}.fq hold all of them; mixed.{1,2}.fq hold the first m pairs, with an
# N in every twelfth read 2 (the default_mixed leg's input).
# The LCG's products stay below 2^53, so every awk computes the same stream.
if ! awk -v n=600 -v m=256 -v out1="$work/base.1.fq" -v out2="$work/base.2.fq" \
    -v outm1="$work/mixed.1.fq" -v outm2="$work/mixed.2.fq" '
function rnd() { seed = (seed * 69069 + 1) % 4294967296; return seed / 4294967296 }
function rc(s,   i, o) { o = ""; for (i = length(s); i >= 1; i--) o = o comp[substr(s, i, 1)]; return o }
function mut(s,   i, o, c) {
    o = ""
    for (i = 1; i <= length(s); i++) { c = substr(s, i, 1); if (i % 8 == 4) c = nxt[c]; o = o c }
    return o
}
BEGIN {
    comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"; comp["N"] = "N"
    nxt["A"] = "C"; nxt["C"] = "G"; nxt["G"] = "T"; nxt["T"] = "A"; nxt["N"] = "N"
    seed = 438
}
/^>/ { next }
{ ref = ref toupper($0) }
END {
    if (length(ref) < 400) exit 1
    L = 150; q = ""; for (i = 0; i < L; i++) q = q "I"
    for (p = 1; p <= n; p++) {
        ins = 300 + int(rnd() * 100); pos = 1 + int(rnd() * (length(ref) - ins))
        frag = substr(ref, pos, ins)
        r1 = substr(frag, 1, L); r2 = rc(substr(frag, ins - L + 1, L))
        if (p % 3 == 0) r2 = mut(r2)
        print "@p" p "/1\n" r1 "\n+\n" q > out1
        print "@p" p "/2\n" r2 "\n+\n" q > out2
        if (p > m) continue
        if (p % 12 == 0) r2 = substr(r2, 1, 74) "N" substr(r2, 76)
        print "@p" p "/1\n" r1 "\n+\n" q > outm1
        print "@p" p "/2\n" r2 "\n+\n" q > outm2
    }
}' "$ref"; then
    fail "could not build the fixture from $VALGRIND_PHIX_FA (it needs at least 400 bases of sequence)"
fi

if ! "$BWA_MEM3" index "$ref" > "$work/index.log" 2>&1; then
    cat "$work/index.log" >&2
    fail "bwa-mem3 index exited nonzero"
fi

# leg NAME FIXTURE [VAR=VALUE ...] -- [MEM_OPTION ...]
# Run `mem` on FIXTURE.1.fq and FIXTURE.2.fq natively and under memcheck with
# the given environment and options; require a clean memcheck run whose SAM
# matches the native one.
leg() {
    local name="$1" fixture="$2"
    shift 2
    local -a env_args=(BWAMEM3_FORCE_TIER=avx2 BWA3_RESCUE_PRUNE_STATS=1 BWA3_RESCUE_ROUND_STATS=1)
    while [[ $1 != -- ]]; do
        env_args+=("$1")
        shift
    done
    shift
    local -a mem_args=(mem "$@" "$ref" "$work/$fixture.1.fq" "$work/$fixture.2.fq")
    if ! env "${env_args[@]}" "$BWA_MEM3" "${mem_args[@]}" \
        > "$work/$name.native.sam" 2> "$work/$name.native.log"; then
        cat "$work/$name.native.log" >&2
        fail "$name: native bwa-mem3 mem exited nonzero"
    fi
    local rc=0
    env "${env_args[@]}" valgrind --tool=memcheck --track-origins=yes --error-exitcode=99 \
        --log-file="$work/$name.vg.log" "$BWA_MEM3" "${mem_args[@]}" \
        > "$work/$name.vg.sam" 2> "$work/$name.vg.err" || rc=$?
    local summary=""
    if [[ -f $work/$name.vg.log ]]; then
        summary="$(sed -nE 's/^==[0-9]+== ERROR SUMMARY: ([0-9]+) errors.*/\1/p' "$work/$name.vg.log")"
    fi
    if [[ $rc -ne 0 || $summary != 0 ]]; then
        cat "$work/$name.vg.log" "$work/$name.vg.err" >&2 || true
        fail "$name: memcheck exit $rc, ${summary:-no} error summary (expected exit 0, 0 errors)"
    fi
    if ! cmp -s "$work/$name.native.sam" "$work/$name.vg.sam"; then
        diff "$work/$name.native.sam" "$work/$name.vg.sam" | head -20 >&2 || true
        fail "$name: SAM under memcheck differs from the native run"
    fi
    echo "ok: $name: 0 memcheck errors, SAM identical to the native run"
}

# stat_of LOG TAG FIELD: FIELD's value on LOG's [TAG] statistics line.
stat_of() {
    sed -nE "s/^\[$2\].*[[:space:]]$3=([0-9]+)([[:space:]].*)?\$/\1/p" "$1"
}

# rescue_stats NAME: read the rescue statistics of NAME's memcheck run into the
# caller's jobs, b1, reused, jobs16, full, parents, p1, staged and rounds, and
# a summary of them into its got and log; require every statistic, rescue jobs,
# and every job staged for the kernels (none proven to fail or reused).
rescue_stats() {
    log="$work/$1.vg.err"
    jobs="$(stat_of "$log" RESCUE_PRUNE jobs)"
    b1="$(stat_of "$log" RESCUE_PRUNE b1)"
    reused="$(stat_of "$log" RESCUE_PRUNE reused)"
    jobs16="$(stat_of "$log" RESCUE_PRUNE jobs16)"
    full="$(stat_of "$log" RESCUE_PRUNE full)"
    parents="$(stat_of "$log" RESCUE_BAND banded_parents)"
    p1="$(stat_of "$log" RESCUE_BAND pass1_banded)"
    staged="$(stat_of "$log" rescue-rounds jobs)"
    rounds="$(stat_of "$log" rescue-rounds rounds)"
    got="jobs=${jobs:-?} b1=${b1:-?} reused=${reused:-?} jobs16=${jobs16:-?} full=${full:-?} staged=${staged:-?}"
    got+=" rounds=${rounds:-?} banded_parents=${parents:-?} pass1_banded=${p1:-?}"
    if [[ -z $jobs || -z $b1 || -z $reused || -z $jobs16 || -z $full || -z $parents || -z $p1 || -z $staged || -z $rounds ]]; then
        cat "$log" >&2
        fail "$1: missing rescue statistics ($got)"
    fi
    if [[ $jobs -eq 0 || $b1 -ne 0 || $reused -ne 0 || $staged -ne $jobs ]]; then
        cat "$log" >&2
        fail "$1: expected rescue jobs, every one staged for the kernels and none proven to fail or reused ($got)"
    fi
}

# kswv_check NAME BITS [ROWPAIR]: the leg's rescue jobs all ran on the BITS-bit
# kswv kernel (none banded, none proven to fail or reused, every staged job of
# that width), their count leaves at least one batch with padded lanes, and for
# the 8-bit kernel the two-row sweep was ROWPAIR (on or off).
kswv_check() {
    local name="$1" bits="$2" rowpair="${3:-}"
    local log got jobs b1 reused jobs16 full parents p1 staged rounds lanes
    rescue_stats "$name"
    if [[ $parents -ne 0 || $p1 -ne 0 ]]; then
        cat "$log" >&2
        fail "$name: expected no banded rescue job ($got)"
    fi
    if [[ $bits == 8 ]]; then
        lanes=32
        if [[ $jobs16 -ne 0 ]]; then
            cat "$log" >&2
            fail "$name: expected only 8-bit rescue jobs ($got)"
        fi
    else
        lanes=16
        if [[ $jobs16 -ne $jobs ]]; then
            cat "$log" >&2
            fail "$name: expected only 16-bit rescue jobs ($got)"
        fi
    fi
    if ((staged % lanes == 0)); then
        cat "$log" >&2
        fail "$name: $staged kswv jobs fill whole $lanes-lane batches, so no batch has padded lanes ($got)"
    fi
    if [[ -n $rowpair ]]; then
        local want="[M::kswv256_u8] AVX2 u8 rescue two-row sweep: $rowpair (BWA3_RESCUE_ROWPAIR)"
        if ! grep -qxF "$want" "$log"; then
            cat "$log" >&2
            fail "$name: kswv256_u8 did not log \"$want\""
        fi
    fi
    echo "ok: $name: $staged rescue jobs on the ${bits}-bit kswv kernel${rowpair:+ (two-row sweep $rowpair)}, not a multiple of $lanes lanes"
}

# mixed_check NAME: the leg ran one rescue round whose 8-bit jobs were banded
# parents followed by kswv jobs, at least one per N mate in the fixture's read 2
# file, and the kswv job count leaves the round's last kswv batch with padded
# lanes.
mixed_check() {
    local name="$1" lanes=32
    local log got jobs b1 reused jobs16 full parents p1 staged rounds kswv n_mates
    n_mates="$(grep -c '^[ACGT]*N[ACGTN]*$' "$work/mixed.2.fq" || true)"
    [[ $n_mates -gt 0 ]] || fail "$name: the mixed fixture has no read 2 with an N"
    rescue_stats "$name"
    if [[ $rounds -ne 1 || $jobs16 -ne 0 ]]; then
        cat "$log" >&2
        fail "$name: expected one rescue round of 8-bit jobs, so the run-wide totals are that round's counts ($got)"
    fi
    # Every staged 8-bit job that is not a banded parent goes to kswv: no rescue
    # job is routed elsewhere on x86 at the default settings (one-band routing is
    # aarch64 only), so the kswv count is derived rather than read.
    kswv=$((staged - parents))
    if [[ $parents -eq 0 || $kswv -eq 0 || $full -lt $n_mates ]]; then
        cat "$log" >&2
        fail "$name: expected banded parents, kswv jobs and at least $n_mates full windows (the fixture's N mates) ($got)"
    fi
    if ((kswv % lanes == 0)); then
        cat "$log" >&2
        fail "$name: $kswv kswv jobs fill whole $lanes-lane batches, so no batch has padded lanes ($got)"
    fi
    echo "ok: $name: one rescue round, $parents banded parents then $kswv 8-bit kswv jobs, not a multiple of $lanes lanes"
}

# --- kswv legs: banding off, so every rescue job is scored by kswv. ---
leg kswv8_onerow base BWA3_RESCUE_BAND=0 BWA3_RESCUE_ROWPAIR=0 -- -t 1
kswv_check kswv8_onerow 8 off
leg kswv8_tworow base BWA3_RESCUE_BAND=0 BWA3_RESCUE_ROWPAIR=1 -- -t 2
kswv_check kswv8_tworow 8 on
leg kswv16 base BWA3_RESCUE_BAND=0 -- -t 1 -A 2
kswv_check kswv16 16

# --- Default configuration (banded rescue on). ---
# default_t2 covers the whole fixture on two threads; default_mixed has to stay
# within one work item, so it cannot stand in for it.
leg default_t2 base -- -t 2
parents="$(stat_of "$work/default_t2.vg.err" RESCUE_BAND banded_parents)"
if [[ -z $parents || $parents -eq 0 ]]; then
    cat "$work/default_t2.vg.err" >&2
    fail "default_t2: expected banded rescue parents, got banded_parents=${parents:-?}"
fi
echo "ok: default_t2: $parents banded rescue parents"

# --- Default configuration, mixed: banded parents and kswv jobs in one round. ---
leg default_mixed mixed -- -t 1
mixed_check default_mixed

completed=1
echo "PASS: valgrind_rescue_smoke"
