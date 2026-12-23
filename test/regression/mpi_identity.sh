#!/usr/bin/env bash
# test/regression/mpi_identity.sh
#
# bwa-mem3.mpi on 1 to 4 MPI ranks must write exactly what bwa-mem3 writes as a
# single process with the same -t and -K. The two binaries come from the same
# tree and flags (`make USE_MPI=1`), and the single-process run is the oracle;
# @PG is left out of every comparison (its CL holds argv[0] and the -o path).
#
# The fixture (test/framework/tie_fixture.sh) is full of equal-score placements
# broken by a hash of each read's global index, so a rank that numbered its
# reads other than from its batches' place in the whole input would differ, and
# its inserts vary, so each batch's insert-size estimate is its own. -K is set
# so the input is at least a dozen batches. Before any of it, the comparison
# itself is checked: a file that differs only in @PG is the same, one with a
# changed record is not.
#
#   1. Paired two-file input, -o a new file: 1, 2, 3 and 4 ranks. From rank 0's
#      per-rank summary, at 2 or more ranks at least two ranks aligned a batch
#      (every rank's first request precedes every repeat, so this holds on
#      any input of two or more batches); the default 1 MiB
#      output block holds whole batches, so the other ranks wrote nothing
#      themselves (every byte went through rank 0). Rank 0's stderr alone is
#      shown: one banner, no line from another rank.
#   2. --compat=bwa-mem2 at 1 and 3 ranks.
#   3. -p interleaved at 2 and 4 ranks, -p with reads that have no mate at 1 to
#      3 (under --compat=bwa-mem at 2), --fast --insert-size-file at 2,
#      single-end at 2 and 3, FASTA single-end at 2.
#   4. Input kinds, all fed by rank 0: gzip and read 1 plain with read 2 gzip
#      at 3 ranks, a `<cmd` input at 2, and -p interleaved on rank 0's
#      standard input at 3 (SKIP when the launcher does not forward standard
#      input).
#   5. Output kinds: two batches of long-named reads whose input and SAM text
#      each pass one 16 MiB message, at 2 ranks to standard output and to a
#      file with a 64 MiB block (an individual rank-1 fragment exceeds 16 MiB,
#      read from rank 0's -v 4 largest-fragment line); at 3
#      ranks standard output, -o onto an existing larger file (replaced),
#      BWA_MEM3_MPI_OUT_BLOCK=65536 (batches hold whole blocks that the other
#      ranks write themselves) and BWA_MEM3_MPI_WINDOW=1; at 2 ranks
#      BWA_MEM3_MPI_FSYNC=1 on a file, on a FIFO (not flushed), on a link to an
#      existing file (written through and flushed, the link kept), and on
#      /dev/stdout; malformed block, window and fsync values, each
#      reported and replaced by its default; OUT_BLOCK=65536 given to rank 0
#      alone, which still reaches rank 1 (it writes blocks itself) and stops
#      nothing. Rank 0's settings line shows each setting. A rank whose
#      $TMPDIR does not exist still prints nothing; an existing owner-only -o
#      file keeps its mode and a new one gets the umask's; an existing -o file
#      of another group of this user's keeps its group; an input FIFO and an
#      output FIFO served by one producer that writes the input before it reads
#      the output complete, as in a single process (input opened first).
#   6. Every batch read in slices (BWA_MEM3_COHORT_SLICE_ALL=1) at 2 ranks.
#   7. Non-vacuity: a single process with another -K writes other output on
#      this input (batch composition matters).
#   8. Refusals and failures, each under a timeout: --bam, --meth, --fastq-list
#      and --legacy-reader exit non-zero on 2 ranks with rank 0's message, once,
#      and no line of rank 1's own; SAM input and files with different numbers
#      of reads stop the run with the single process's message, leaving an
#      existing -o file as it was; another insert-size file behind the same
#      name on rank 1 stops it naming insert_size;
#      --fast without -I runs on 2 ranks with the warning that its output may
#      differ; --fast -I on 2 ranks and --fast on 1 equal the single-process
#      runs; a missing read 2 stops at 2 ranks; an empty -o name is refused
#      before any alignment; 1 rank launched with MV2_COMM_WORLD_SIZE=2 (a
#      launcher that says it started more processes than MPI sees) stops with
#      an ERROR naming the variable and makes no output. On 2 ranks whose rank 1 differs: another
#      BWA_MEM3_CHUNK_CAP stops the run before any alignment, naming the
#      variable, and leaves an existing -o file, or the file behind an -o
#      link, as it was and no temporary file; so does a bwa-mem3 variable set
#      on rank 1 only, before the index is loaded and with nothing on
#      standard output; another reference under the same name (rank 1 run in
#      another directory) stops it naming header_hash (another contig name)
#      or index_hash (one base substituted), with no output, and a seed index
#      of another reference of the same length stops it naming
#      seed_index_sample; a rank that
#      cannot open the -o file (another directory) is reported, and rank 0
#      writes the single-process output; so does a peer whose -o temporary
#      name is a node-local regular file, FIFO or link (each warning gives
#      that check's reason), also at 3 ranks with one such peer, where the
#      verified peer writes nothing; behind identical -H headers, other
#      contig names, annotations, ALT contigs, ALT mappings or exclusions
#      stop the run (index_hash), and the same such configuration runs and
#      equals the single-process output; a rank without the index stops the
#      run with its error and the hint after it printed once, prefixed with
#      its rank, and no output. A `<cmd` input whose command fails stops the
#      run with main_mem's message.
#   9. bwa-mem3.mpi's `version` names its MPI library; bwa-mem3's does not,
#      and bwa-mem3 links no MPI library (ldd or otool; a SKIP when neither can
#      list it, a FAIL with MPI_IDENTITY_REQUIRE_TOOLS=1).
# With CHR22_FA and CHR22_SIM_DIR, also the chr22 fixture's gzip pairs at 1
# and 4 ranks.
#
# Each launch passes its environment through `env` on the launcher's command
# line, which every launcher forwards; each runs under a timeout (the script's
# own where timeout(1) is missing, checked first, which like timeout(1) ends the
# launch's whole process group), so a hang is a FAIL. The BWA_MEM3_MPI_*
# settings are cleared first; only the legs that test them set them. Any early exit fails: the script prints a FAIL: line and exits
# nonzero unless it reached its last check.
#
# Inputs:
#   BWA_MEM3      — the default binary (the oracle)
#   BWA_MEM3_MPI  — bwa-mem3.mpi from the same tree and flags
#   MPIRUN        — the launcher (default: mpirun)
#   MPIRUN_FLAGS  — its flags, split on spaces (e.g. "--oversubscribe --bind-to none")
#   MPI_IDENTITY_TIMEOUT — seconds per launch (default 180)
#   MPI_IDENTITY_REQUIRE_TOOLS — 1: a check that cannot run here (a launcher
#                   that does not forward standard input, no ldd or otool) is
#                   a FAIL, not a SKIP
#   CHR22_FA, CHR22_SIM_DIR — optional: the chr22 reference (indexed) and the
#                   directory holding reads.r1.fastq.gz and reads.r2.fastq.gz

set -Eeuo pipefail
failed=0
completed=0
trap 'rc=$?; failed=1; echo "FAIL: line $LINENO: $BASH_COMMAND exited $rc"' ERR
export LC_ALL=C

for v in BWA_MEM3 BWA_MEM3_MPI; do
    [[ -n "${!v:-}" && -x "${!v}" ]] || {
        echo "FAIL: $v must name an executable (got '${!v:-}')"
        exit 1
    }
done
abs() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }
CALLER_PWD=$PWD
BWA_MEM3=$(abs "$BWA_MEM3")
BWA_MEM3_MPI=$(abs "$BWA_MEM3_MPI")
MPIRUN=${MPIRUN:-mpirun}
command -v "$MPIRUN" > /dev/null || {
    echo "FAIL: no MPI launcher '$MPIRUN' (set MPIRUN)"
    exit 1
}
# A launcher given as a path is made absolute: every launch runs in $OUT_DIR.
[[ $MPIRUN != */* ]] || MPIRUN=$(abs "$MPIRUN")
# The BWA_MEM3_MPI_* settings come only from the legs that test them: a value
# in the caller's environment would change every default this checks.
unset BWA_MEM3_MPI_OUT_BLOCK BWA_MEM3_MPI_WINDOW BWA_MEM3_MPI_FSYNC BWA_MEM3_MPI_INPUT
read -r -a MPIRUN_ARGS <<< "${MPIRUN_FLAGS:-}"
TIMEOUT_S=${MPI_IDENTITY_TIMEOUT:-180}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUT_DIR="$(mktemp -d "${TMPDIR:-/tmp}/bwamem3-mpi-identity.XXXXXX")"
# Absolute before the cd into it: with a relative TMPDIR the watchdog's marker
# and the exit trap's cleanup would resolve inside the scratch directory.
OUT_DIR=$(cd "$OUT_DIR" && pwd)
on_exit() {
    local rc=$?
    rm -rf "$OUT_DIR"
    if [[ $completed != 1 ]]; then
        [[ $failed == 1 ]] || echo "FAIL: mpi_identity.sh stopped before its last check (status $rc)"
        [[ $rc -ne 0 ]] || rc=1
    fi
    exit "$rc"
}
trap on_exit EXIT
cd "$OUT_DIR"

fail() { # <message> [stderr file of the failing command]
    failed=1
    echo "FAIL: $1"
    if [[ -n ${2:-} && -s $2 ]]; then
        echo "--- stderr ($2, last 40 lines) ---"
        tail -n 40 "$2"
    fi
    exit 1
}

# with_timeout <seconds> <command...>: the command's status, or 124 when it
# ran out of time (as timeout(1) returns), so a hang never passes for a
# refusal.
with_timeout() {
    local s=$1
    shift
    if command -v timeout > /dev/null; then
        timeout -k 10 "$s" "$@"
        return
    fi
    with_timeout_fallback "$s" "$@"
}

# The same without timeout(1) (macOS has none): a watchdog that marks the
# timeout before it ends the command. The command runs in a process group of
# its own (job control, set -m), and the watchdog ends the whole group: a
# launcher's child that outlives it would otherwise keep the launch's
# standard output open, and a caller reading it would wait for that child.
# Once the command ends, what is left of its group is ended too.
with_timeout_fallback() {
    local s=$1
    shift
    set -m
    "$@" 0<&0 & # a background command's standard input is /dev/null unless given
    local pid=$! rc=0 mark
    set +m
    mark="$OUT_DIR/.timed-out.$pid"
    (
        sleep "$s"
        : > "$mark"
        kill -TERM -- "-$pid" 2> /dev/null
        sleep 10
        kill -KILL -- "-$pid" 2> /dev/null
    ) > /dev/null 2>&1 &
    local dog=$!
    wait "$pid" || rc=$?
    kill "$dog" 2> /dev/null || true
    kill -KILL -- "-$pid" 2> /dev/null || true
    if [[ -e $mark ]]; then
        rm -f "$mark"
        return 124
    fi
    return "$rc"
}

# The fallback, whichever this host uses: a hang is 124, a status passes through.
rc=0
with_timeout_fallback 1 sleep 30 || rc=$?
[[ $rc -eq 124 ]] || fail "with_timeout_fallback: a command that ran out of time returned $rc, not 124"
rc=0
with_timeout_fallback 30 sh -c 'exit 3' || rc=$?
[[ $rc -eq 3 ]] || fail "with_timeout_fallback: a command's status 3 came back as $rc"
# A launcher that ends on the timeout's signal but leaves a child holding its
# standard output: reading that output must still end with the timeout.
rc=0
start=$SECONDS
held=$(with_timeout_fallback 1 sh -c 'sleep 30 & wait') || rc=$?
[[ $rc -eq 124 && -z $held ]] || fail "with_timeout_fallback: a launcher with a child returned $rc, not 124"
[[ $((SECONDS - start)) -lt 10 ]] \
    || fail "with_timeout_fallback: its child kept the output open for $((SECONDS - start)) s after the timeout"
echo "PASS: a command that runs out of time is a timeout (124), not its signal status, and its children end with it"

# mpi <np> <tag> <env...> -- <mem args...>: run bwa-mem3.mpi mem on <np> ranks
# with standard input from /dev/null (or $MPI_STDIN), standard output to
# <tag>.out and standard error to <tag>.err; the status is returned.
mpi() {
    local np=$1 tag=$2
    shift 2
    local envs=()
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    with_timeout "$TIMEOUT_S" "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} -np "$np" \
        env ${envs[@]+"${envs[@]}"} "$BWA_MEM3_MPI" mem "$@" < "${MPI_STDIN:-/dev/null}" > "$tag.out" 2> "$tag.err"
}

# strip_pg <SAM file>: the file without its @PG records, every other line as
# it was. grep ends a last line that has no newline with one, so a marker line
# then says it had none: a writer that drops the final newline still compares
# different. A read error fails (grep's 2); only "no line left" (1) passes.
strip_pg() {
    local rc=0
    grep -v '^@PG' "$1" || rc=$?
    [[ $rc -le 1 ]] || return "$rc"
    if [[ -s $1 && $(tail -c 1 "$1" | od -An -tx1 | tr -d ' \n') != 0a ]]; then
        echo '# no newline at the end of the file'
    fi
}
# same_as <expected, @PG removed> <SAM file> <what differs> [stderr file]
same_as() {
    strip_pg "$2" > "$2.nopg" || fail "$3: $2 could not be read" "${4:-}"
    if ! cmp -s "$1" "$2.nopg"; then
        diff "$1" "$2.nopg" | head -6 || true
        fail "$3" "${4:-}"
    fi
}

# same_as itself, before any parity check relies on it: a file that differs
# only in @PG is the same, and one changed record is not.
printf '@HD\tVN:1.6\n@PG\tID:a\nr1\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n' > selftest.sam
strip_pg selftest.sam > selftest.nopg
# awk with a tab FS, not sed: POSIX leaves \t in a sed pattern undefined, and
# a sed that read it as a literal t would leave the record unchanged.
awk 'BEGIN { FS = OFS = "\t" } /^@PG/ { $0 = "@PG\tID:b" } { print }' selftest.sam > selftest.pg.sam
awk 'BEGIN { FS = OFS = "\t" } !/^@/ { $4 = 2 } { print }' selftest.sam > selftest.pos.sam
cmp -s selftest.sam selftest.pos.sam && fail "same_as self-test: the changed record is unchanged"
(same_as selftest.nopg selftest.pg.sam "same_as self-test") > selftest.out 2>&1 \
    || fail "same_as self-test: a file that differs only in @PG compared different" selftest.out
if (same_as selftest.nopg selftest.pos.sam "same_as self-test") > selftest.out 2>&1; then
    fail "same_as self-test: a changed record compared the same"
fi
head -c "$(($(wc -c < selftest.sam) - 1))" selftest.sam > selftest.nonl.sam
if (same_as selftest.nopg selftest.nonl.sam "same_as self-test") > selftest.out 2>&1; then
    fail "same_as self-test: a file without its final newline compared the same"
fi
# Empty expected content distinguishes read-error propagation from an ordinary
# content mismatch, which would also reject a nonempty expected record.
: > selftest.empty
printf '@PG\tID:test\n' > selftest.onlypg
same_as selftest.empty selftest.empty "same_as empty self-test"
same_as selftest.empty selftest.onlypg "same_as PG-only self-test"
if (same_as selftest.empty selftest.missing.sam "same_as self-test") > selftest.out 2>&1; then
    fail "same_as self-test: an unreadable file compared equal to empty input"
fi
echo "PASS: same_as ignores @PG and catches a changed record, a missing final newline and an unreadable file"

# Standard error is searched with grep -a: Open MPI's notice of an abort can
# end in a NUL byte.
#
# summary_check <tag> <np> <non-root writes: zero|some|any>: rank 0's per-rank
# summary has a line per rank; with 2 or more ranks at least two aligned a
# batch; the other ranks wrote nothing themselves (zero) or some rank did (some).
summary_check() {
    local tag=$1 np=$2 writes=$3 busy=0 own=0 r n
    for ((r = 0; r < np; r++)); do
        local line
        line=$(grep -aE "^\[M::mpi\] rank $r of $np aligned [0-9]+ batches; wrote [0-9]+ bytes itself and [0-9]+ through rank 0$" "$tag.err") \
            || fail "$tag: no summary for rank $r of $np" "$tag.err"
        n=$(echo "$line" | awk '{ print $7 }')
        if [[ $n -gt 0 ]]; then busy=$((busy + 1)); fi
        if [[ $r -gt 0 ]]; then
            n=$(echo "$line" | awk '{ print $10 }')
            own=$((own + n))
        fi
    done
    [[ $np -eq 1 || $busy -ge 2 ]] || fail "$tag: fewer than two of $np ranks aligned a batch" "$tag.err"
    case $writes in
        zero) [[ $own -eq 0 ]] || fail "$tag: ranks other than 0 wrote $own bytes themselves; a batch held a whole block" "$tag.err" ;;
        some) [[ $own -gt 0 ]] || fail "$tag: no rank other than 0 wrote a block itself" "$tag.err" ;;
    esac
    # Rank 0's stderr only: one banner, and no line from another rank.
    [[ $(grep -ac '^Executing in' "$tag.err") -eq 1 ]] || fail "$tag: not exactly one banner on stderr" "$tag.err"
    if grep -aq '^\[rank [0-9]' "$tag.err"; then fail "$tag: another rank printed to stderr" "$tag.err"; fi
    grep -aqE '^\[M::mpi\] rank 0 scanned [0-9]+ reads in [0-9]+ batches' "$tag.err" \
        || fail "$tag: no scan rate" "$tag.err"
}

# settings_check <tag> <text>: rank 0's settings line holds <text>.
settings_check() {
    grep -aE '^\[M::mpi\] [0-9]+ ranks; ' "$1.err" | grep -aqF -- "$2" \
        || fail "$1: the settings line does not say '$2'" "$1.err"
}

# shellcheck source=test/framework/tie_fixture.sh
source "$HERE/../framework/tie_fixture.sh"
tie_fixture_generate . || fail "fixture generation"
"$BWA_MEM3" index ref.fa 2> index.err || fail "index" index.err
awk 'NR == FNR { a[NR] = $0; next } { b[FNR] = $0 }
     END { for (i = 1; i <= FNR; i += 4) { for (j = 0; j < 4; j++) print a[i + j]; for (j = 0; j < 4; j++) print b[i + j] } }' \
    r1.fq r2.fq > il.fq
# Mixed -p input: every 7th pair has no 2nd read and every 50th a 3rd read of
# the same name, so reads and templates are numbered differently.
awk '{ rec = (NR % 4 == 1) ? $0 : rec "\n" $0 }
     NR % 4 == 0 { n++; t = int((n - 1) / 2); m = (n - 1) % 2
         if (!(m == 1 && t % 7 == 3)) print rec
         if (m == 1 && t % 50 == 20) print rec }' il.fq > mixed.fq
awk 'NR % 4 == 1 { print ">" substr($0, 2) } NR % 4 == 2 { print }' r1.fq > r1.fa
gzip -c r1.fq > r1.fq.gz
gzip -c r2.fq > r2.fq.gz
KPE=120000
KSE=60000

# oracle <tag> <mem args...>: the single-process output, @PG removed, in <tag>.ord.nopg.
oracle() {
    local tag=$1
    shift
    "$BWA_MEM3" mem -t 2 "$@" > "$tag.ord.sam" 2> "$tag.ord.err" || fail "$tag: single-process run" "$tag.ord.err"
    strip_pg "$tag.ord.sam" > "$tag.ord.nopg"
}

# leg <tag> <oracle tag> <ranks> <writes> <env...> -- <mem args after -t, with -o @OUT@ or none>
leg() {
    local tag=$1 ord=$2 ranks=$3 writes=$4 np
    shift 4
    local envs=()
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    for np in $ranks; do
        local t="$tag.np$np" args=() a out=""
        for a in "$@"; do
            if [[ $a == @OUT@ ]]; then
                out="$t.sam"
                a=$out
            fi
            args+=("$a")
        done
        mpi "$np" "$t" ${envs[@]+"${envs[@]}"} -- -t 2 "${args[@]}" || fail "$t: exit status $?" "$t.err"
        [[ -n $out ]] || out="$t.out"
        same_as "$ord.ord.nopg" "$out" "$t: $np ranks differ from one process" "$t.err"
        summary_check "$t" "$np" "$writes"
        if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail "$t: a temporary output file was left"; fi
        echo "PASS: $t: $np ranks write the single-process output"
    done
}

# --- 9. version and linkage ---------------------------------------------------------
"$BWA_MEM3_MPI" version > ver.mpi || fail "bwa-mem3.mpi version"
grep -q '^MPI: .' ver.mpi || fail "bwa-mem3.mpi version names no MPI library"
"$BWA_MEM3" version > ver.def || fail "bwa-mem3 version"
if grep -q '^MPI:' ver.def; then fail "bwa-mem3 version names an MPI library"; fi
echo "PASS: bwa-mem3.mpi version names its MPI library and bwa-mem3 version names none"
linkage=0
if command -v ldd > /dev/null && ldd "$BWA_MEM3" > ldd.out 2>&1; then
    linkage=1
elif command -v otool > /dev/null && otool -L "$BWA_MEM3" > ldd.out 2>&1; then
    linkage=1
fi
if [[ $linkage -eq 1 ]]; then
    if grep -qi 'libmpi\|mpich' ldd.out; then fail "bwa-mem3 links an MPI library: $(grep -i 'mpi' ldd.out)"; fi
    echo "PASS: bwa-mem3 links no MPI library"
elif [[ ${MPI_IDENTITY_REQUIRE_TOOLS:-0} == 1 ]]; then
    fail "neither ldd nor otool could list bwa-mem3's libraries"
else
    echo "SKIP: neither ldd nor otool could list bwa-mem3's libraries; its MPI linkage is unchecked"
fi

# --- 1-3. input shapes --------------------------------------------------------------
oracle pe -K "$KPE" ref.fa r1.fq r2.fq
leg pe pe "1 2 3 4" zero -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq
batches=$(awk '/^\[M::mpi\] rank 0 scanned/ { print $8 }' pe.np2.err)
[[ $batches -ge 12 ]] || fail "pe: only $batches batches; lower -K"

oracle compat --compat=bwa-mem2 -K "$KPE" ref.fa r1.fq r2.fq
leg compat compat "1 3" any -- --compat=bwa-mem2 -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq
oracle il -K "$KPE" -p ref.fa il.fq
leg il il "2 4" any -- -K "$KPE" -o @OUT@ -p ref.fa il.fq
oracle smart -K "$KPE" -p ref.fa mixed.fq
leg smart smart "1 2 3" any -- -K "$KPE" -o @OUT@ -p ref.fa mixed.fq
oracle smartcompat -K "$KPE" --compat=bwa-mem -p ref.fa mixed.fq
leg smartcompat smartcompat "2" any -- -K "$KPE" --compat=bwa-mem -o @OUT@ -p ref.fa mixed.fq
"$BWA_MEM3" pestat -n 2000 -o ins.tsv ref.fa r1.fq r2.fq 2> ins.err || fail "pestat" ins.err
oracle insfile -K "$KPE" --fast --insert-size-file ins.tsv ref.fa r1.fq r2.fq
leg insfile insfile "2" any -- -K "$KPE" --fast --insert-size-file ins.tsv -o @OUT@ ref.fa r1.fq r2.fq
oracle se -K "$KSE" ref.fa r1.fq
leg se se "2 3" any -- -K "$KSE" -o @OUT@ ref.fa r1.fq
oracle fasta -K "$KSE" ref.fa r1.fa
leg fasta fasta "2" any -- -K "$KSE" -o @OUT@ ref.fa r1.fa

# Startup fairness must also terminate below the rank count, with a window of
# one. -K 1 cuts after two records; four records are exactly two batches.
for reads in 0 1 4; do
    awk -v lines="$((reads * 4))" 'NR <= lines' r1.fq > "short.$reads.fq"
    oracle "short.$reads" -K 1 ref.fa "short.$reads.fq"
    mpi 4 "short.$reads" BWA_MEM3_MPI_WINDOW=1 -- -t 2 -K 1 -o "short.$reads.sam" ref.fa "short.$reads.fq" \
        || fail "short.$reads: startup fairness did not terminate" "short.$reads.err"
    same_as "short.$reads.ord.nopg" "short.$reads.sam" "short.$reads: short-input output differs" "short.$reads.err"
    expected=$reads
    [[ $reads -eq 4 ]] && expected=2
    batches=$(awk '/^\[M::mpi\] rank 0 scanned/ { print $8 }' "short.$reads.err")
    busy=$(awk '/^\[M::mpi\] rank [0-9]+ of 4 aligned/ && $7 > 0 { n++ } END { print n + 0 }' "short.$reads.err")
    [[ $batches -eq $expected && $busy -eq $expected ]] \
        || fail "short.$reads: $batches batches used $busy distinct ranks, expected $expected" "short.$reads.err"
    [[ $(grep -acE '^\[M::mpi\] rank [0-3] of 4 aligned ' "short.$reads.err") -eq 4 ]] \
        || fail "short.$reads: not every rank closed and reported its summary" "short.$reads.err"
done
[[ $(awk '/^\[M::mpi\] rank [0-9]+ of 4 aligned/ && $7 > 0 { n++ } END { print n + 0 }' pe.np4.err) -eq 4 ]] \
    || fail 'pe.np4: with enough batches every rank must participate' pe.np4.err
echo 'PASS: empty/one/two-batch inputs terminate with four ranks and window1; enough batches use every rank'

# --- 4. input kinds -------------------------------------------------------------------
leg gz pe "3" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq.gz r2.fq.gz
leg mixed pe "3" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq.gz
leg cmdin se "2" any -- -K "$KSE" -o @OUT@ ref.fa "<gzip -dc r1.fq.gz"
# Standard input reaches rank 0 only through the launcher, which not every
# launcher build forwards (Open MPI 5 on macOS delivers no end of input).
if printf 'x\n' | with_timeout 20 "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} -np 1 wc -c 2> stdin.probe.err \
    | grep -qx ' *2'; then
    # An input smaller than one pipe buffer, which every forwarding launcher
    # delivers, so the stdin path on rank 0 is tested on each of them. Its two
    # batches reach two ranks with a window of one (as in the short-input loop).
    MPI_STDIN=short.4.fq leg stdin-small short.4 "3" any BWA_MEM3_MPI_WINDOW=1 -- -K 1 -o @OUT@ ref.fa -
    # A large input needs flow control: Hydra (MPICH's mpiexec, and the
    # launchers built on it) writes standard input to rank 0 without waiting
    # and aborts once rank 0, which stops reading while its scan window is
    # full, falls a pipe buffer behind: with "process reading stdin too
    # slowly", or (MPICH 4.0 on Ubuntu 22.04) with only a broken pipe on its
    # control socket. The probe sends 1 MiB to a reader that waits first: a
    # launcher with flow control delivers all of it. Hydra is told by the
    # banner its --version prints (ui/mpich/utils.c, mpiexec/options.c).
    head -c 1048576 /dev/zero > stdin.flow.in
    flow=$(with_timeout 30 "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} -np 1 sh -c 'sleep 2; wc -c' \
        < stdin.flow.in 2> stdin.flow.err) || true
    banner=$(with_timeout 20 "$MPIRUN" --version 2> /dev/null) || true
    if [[ $flow =~ ^[[:space:]]*1048576[[:space:]]*$ ]]; then
        MPI_STDIN=il.fq leg stdin il "3" any -- -K "$KPE" -o @OUT@ -p ref.fa -
    elif [[ $banner == *$'\n'"HYDRA build details:"* || $banner == "HYDRA build details:"* ]] \
        && grep -qE 'reading stdin too slowly|error writing to control socket|HYDU_sock_write .*Broken pipe' \
            stdin.flow.err; then
        # A property of the launcher, not a missing tool, so this skips even
        # under MPI_IDENTITY_REQUIRE_TOOLS=1. Any other failure, or one under
        # another launcher, is not Hydra's and is reported below.
        echo "SKIP: stdin: '$MPIRUN' forwards standard input without flow control (Hydra); a large input on stdin aborts the launcher, so use a file, a FIFO path or <cmd"
    elif [[ ${MPI_IDENTITY_REQUIRE_TOOLS:-0} == 1 ]]; then
        fail "stdin: the flow-control probe failed under '$MPIRUN' (delivered '${flow//[[:space:]]/}' of 1048576 bytes)" stdin.flow.err
    else
        echo "SKIP: stdin: the flow-control probe failed under '$MPIRUN' (MPI_IDENTITY_REQUIRE_TOOLS=1 makes this a FAIL)"
    fi
elif [[ ${MPI_IDENTITY_REQUIRE_TOOLS:-0} == 1 ]]; then
    fail "stdin: '$MPIRUN' does not forward standard input to rank 0" stdin.probe.err
else
    echo "SKIP: stdin: '$MPIRUN' does not forward standard input to rank 0 (MPI_IDENTITY_REQUIRE_TOOLS=1 makes this a FAIL)"
fi

# --- 5. output kinds ------------------------------------------------------------------
leg stdout pe "3" any -- -K "$KPE" ref.fa r1.fq r2.fq
# A larger existing file at the -o path: the output replaces it whole.
head -c 8000000 /dev/zero | tr '\0' 'x' > big.np3.sam
[[ $(wc -c < big.np3.sam) -gt $(wc -c < pe.ord.sam) ]] || fail "big: the existing file is not larger than the output"
leg big pe "3" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq
# A valid output name whose usual temporary suffix would exceed NAME_MAX
# must still use a temporary file, not lose failure atomicity by streaming.
name_max=$(getconf NAME_MAX .)
[[ $name_max =~ ^[0-9]+$ && $name_max -ge 32 ]] || fail "unsupported NAME_MAX '$name_max'"
printf -v longname '%0*d' "$((name_max - 1))" 0
echo 'keep long output' > "$longname"
rc=0
mpi 2 longfail -- -t 2 -K "$KPE" -o "$longname" ref.fa '<false' || rc=$?
[[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "longfail: exit status $rc, expected an input failure" longfail.err
grep -aqF 'ERROR: input command `<false' longfail.err || fail "longfail: not the input command failure" longfail.err
[[ $(cat "$longname") == 'keep long output' ]] || fail 'longfail: the existing long-named output was changed'
mpi 2 longname -- -t 2 -K "$KPE" -o "$longname" ref.fa r1.fq r2.fq || fail "longname: exit status $?" longname.err
strip_pg "$longname" > longname.nopg
cmp -s pe.ord.nopg longname.nopg || fail 'longname: 2 ranks differ from one process' longname.err
summary_check longname 2 zero
settings_check longname "renamed to $longname at the end"
# The launch wrapper's PID becomes rank 0's PID through exec. Plant both
# kinds of collision at that compact name: neither belongs to the run.
for kind in file link; do
    echo 'keep long output' > "$longname"
    echo 'keep collision' > collision.target
    # shellcheck disable=SC2016 # The launched shell expands its PID and argv.
    collision_start='name="bwa-mem3.mpi-tmp.$$"; printf "%s\n" "$name" > collision.name; if [ "$0" = link ]; then ln -s collision.target "$name"; else printf "keep collision\n" > "$name"; fi; exec "$@"'
    rc=0
    with_timeout "$TIMEOUT_S" "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} \
        -np 1 sh -c "$collision_start" "$kind" "$BWA_MEM3_MPI" mem -t 2 -K "$KPE" -o "$longname" ref.fa r1.fq r2.fq : \
        -np 1 "$BWA_MEM3_MPI" mem -t 2 -K "$KPE" -o "$longname" ref.fa r1.fq r2.fq \
        < /dev/null > collision.out 2> collision.err || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "collision $kind: exit status $rc, expected a creation refusal" collision.err
    cname=$(cat collision.name)
    grep -aqF "[E::mpi] cannot create ./$cname:" collision.err || fail "collision $kind: no temporary-file creation error" collision.err
    [[ $(cat "$longname") == 'keep long output' && $(cat collision.target) == 'keep collision' ]] \
        || fail "collision $kind: the destination or link target was changed"
    [[ $(cat "$cname") == 'keep collision' ]] || fail "collision $kind: the preexisting temporary name was changed or removed"
    if [[ $kind == link ]]; then [[ -L $cname ]] || fail 'collision: the preexisting link was replaced'; fi
    [[ ! -s collision.out ]] || fail "collision $kind: a refused run wrote output"
    rm "$cname"
done
if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail 'longname: a temporary output file was left'; fi
echo 'PASS: a long output name uses atomic rename; failures and temporary-name collisions preserve existing files'
# Messages larger than one 16 MiB piece: two batches, each over 16 MiB of
# input (long read names) and of SAM text, so rank 1's batch goes to it and
# its text back through rank 0 (standard output) in several pieces.
pad=$(printf '%080d' 0)
awk -v pad="$pad" '{ l[NR] = $0 }
    END { for (c = 0; c < 16; c++) for (i = 1; i <= NR; i++) {
              if (i % 4 == 1) { n = substr(l[i], 2); sub(/\/1$/, "", n); print "@c" c "_" n "_" pad }
              else print l[i] } }' r1.fq > huge.fq
oracle huge -K 6400000 ref.fa huge.fq
leg huge huge "2" zero -- -K 6400000 ref.fa huge.fq
grep -aqE '^\[M::mpi\] rank 0 scanned [0-9]+ reads in 2 batches' huge.np2.err || fail "huge: not two batches" huge.np2.err
[[ $(awk '{ s += length($0) + 1 } END { print s }' huge.fq) -gt $((2 * 16777216)) ]] || fail "huge: the input is not two 16 MiB batches"
via=$(awk '/^\[M::mpi\] rank 1 of 2 aligned 1 batches;/ { print $14 }' huge.np2.err)
if grep -aq 'largest fragment' huge.np2.err; then fail 'huge: the largest-fragment line is printed below -v 4' huge.np2.err; fi
[[ -n $via && $via -gt 16777216 ]] || fail "huge: rank 1 did not send over 16 MiB of text through rank 0 (${via:-no batch})" huge.np2.err
# Both batches plus the header fit one 64 MiB block: whichever batch rank 1
# owns is one individual fragment over DATA_PIECE, not two smaller fragments.
# -v 4 adds rank 0's per-rank largest-fragment line.
leg hugeblock huge "2" zero BWA_MEM3_MPI_OUT_BLOCK=67108864 -- -v 4 -K 6400000 -o @OUT@ ref.fa huge.fq
largest=$(awk '/^\[M::mpi\] rank 1 largest fragment [0-9]+ bytes$/ { print $6 }' hugeblock.np2.err)
[[ -n $largest && $largest -gt 16777216 ]] || fail "hugeblock: no individual rank-1 fragment exceeded DATA_PIECE (${largest:-missing})" hugeblock.np2.err
echo "PASS: huge: batches and texts over one 16 MiB message"
leg block64k pe "3" some BWA_MEM3_MPI_OUT_BLOCK=65536 -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq
settings_check block64k.np3 "every rank writes its batches to block64k.np3.sam.mpi-tmp."
settings_check block64k.np3 "output block 65536 bytes"
settings_check pe.np2 "window 6 batches; output block 1048576 bytes; fsync off"
leg window1 pe "3" any BWA_MEM3_MPI_WINDOW=1 BWA_MEM3_MPI_OUT_BLOCK=65536 -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq
settings_check window1.np3 "window 1 batches"
leg fsync pe "2" any BWA_MEM3_MPI_FSYNC=1 -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq
settings_check fsync.np2 "fsync on"
# A rank whose $TMPDIR does not exist still keeps its standard error to
# itself (in /tmp): one banner, and no line from another rank.
leg tmpdir pe "2" zero TMPDIR="$OUT_DIR/no-such-dir" -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq
# The output's mode is what a single process leaves: an existing file keeps
# its own (here owner-only, whatever the umask), a new one gets the umask's.
# (A umask without read permission is not tried: the launcher itself fails.)
mode_of() { stat -c %a "$1" 2> /dev/null || stat -f %Lp "$1"; }
printf 'old\n' > private.np2.sam
chmod 600 private.np2.sam
(
    umask 022
    mpi 2 private.np2 -- -t 2 -K "$KPE" -o private.np2.sam ref.fa r1.fq r2.fq
) || fail "private: exit status $?" private.np2.err
[[ $(mode_of private.np2.sam) == 600 ]] || fail "private: an owner-only output became mode $(mode_of private.np2.sam)"
same_as pe.ord.nopg private.np2.sam "private: 2 ranks differ from one process" private.np2.err
(
    umask 027
    mpi 2 newmode.np2 -- -t 2 -K "$KPE" -o newmode.np2.sam ref.fa r1.fq r2.fq
) || fail "newmode: exit status $?" newmode.np2.err
[[ $(mode_of newmode.np2.sam) == 640 ]] || fail "newmode: a new output under umask 027 is mode $(mode_of newmode.np2.sam), not 640"
if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail "modes: a temporary output file was left"; fi
echo "PASS: modes: an existing output keeps its mode, and a new one gets the umask's"
# An existing output also keeps its group, when this user is in it: the
# output is published as a new file, so rank 0 gives it the old one's group
# (ACLs are not carried over). Skipped when the user has no group other than
# the one a new file here gets.
group_of() { stat -c %g "$1" 2> /dev/null || stat -f %g "$1"; }
: > group.probe
new_gid=$(group_of group.probe)
rm -f group.probe
other_gid=
for g in $(id -G); do
    if [[ $g != "$new_gid" ]]; then
        other_gid=$g
        break
    fi
done
if [[ -z $other_gid ]]; then
    echo "SKIP: group: this user has no group other than $new_gid"
else
    printf 'old\n' > group.np2.sam
    chgrp "$other_gid" group.np2.sam || fail "group: cannot give the output group $other_gid"
    mpi 2 group.np2 -- -t 2 -K "$KPE" -o group.np2.sam ref.fa r1.fq r2.fq || fail "group: exit status $?" group.np2.err
    [[ $(group_of group.np2.sam) == "$other_gid" ]] \
        || fail "group: an output of group $other_gid became group $(group_of group.np2.sam)"
    same_as pe.ord.nopg group.np2.sam "group: 2 ranks differ from one process" group.np2.err
    if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail "group: a temporary output file was left"; fi
    echo "PASS: group: an existing output keeps its group ($other_gid)"
fi
# Replacing an existing output in a directory whose default ACL names a user:
# the new file has the old one's mode and no ACL, so the restored group bits
# do not become that user's access (Linux POSIX ACLs; skipped where setfacl
# is missing or the file system has no ACLs).
acl_user=$(id -un)
mkdir -p acl.dir
printf 'old\n' > acl.dir/out.sam
chmod 640 acl.dir/out.sam
if [[ $(uname -s) != Linux ]] || ! command -v setfacl > /dev/null 2>&1 || ! command -v getfacl > /dev/null 2>&1 \
    || ! setfacl -d -m "u:$acl_user:rw" acl.dir 2> /dev/null; then
    if [[ $(uname -s) == Linux && ${MPI_IDENTITY_REQUIRE_TOOLS:-0} == 1 ]]; then
        fail "acl: no POSIX default ACLs here (setfacl and getfacl, and a file system with ACLs; MPI_IDENTITY_REQUIRE_TOOLS=1)"
    fi
    echo "SKIP: acl: no POSIX default ACLs here (Linux, setfacl and getfacl, and a file system with ACLs)"
else
    mpi 2 acl.np2 -- -t 2 -K "$KPE" -o acl.dir/out.sam ref.fa r1.fq r2.fq || fail "acl: exit status $?" acl.np2.err
    [[ $(mode_of acl.dir/out.sam) == 640 ]] || fail "acl: the output became mode $(mode_of acl.dir/out.sam), not 640"
    acl_out=$(getfacl -cp acl.dir/out.sam 2>&1) || fail "acl: getfacl could not read the replaced output: $acl_out"
    if grep -q "^user:$acl_user:" <<< "$acl_out"; then
        fail "acl: the replaced output kept the directory's named-user entry: $(tr '\n' ' ' <<< "$acl_out")"
    fi
    same_as pe.ord.nopg acl.dir/out.sam "acl: 2 ranks differ from one process" acl.np2.err
    echo "PASS: acl: an output replaced in a directory with a default ACL keeps its mode and gets no inherited ACL"
fi
# reap_within <pid> <seconds>: wait up to that long for a background helper;
# then end it and the processes it started (a cat blocked opening a FIFO) and
# return 124. Otherwise return its exit status.
reap_within() {
    local pid=$1 i
    for ((i = 0; i < $2 * 10; i++)); do
        if ! kill -0 "$pid" 2> /dev/null; then
            wait "$pid"
            return
        fi
        sleep 0.1
    done
    pkill -P "$pid" 2> /dev/null || true
    kill "$pid" 2> /dev/null || true
    wait "$pid" 2> /dev/null || true
    return 124
}
# Through rank 0 onto a FIFO, a link to an existing file, and the launcher's
# standard output by name, with BWA_MEM3_MPI_FSYNC=1, which flushes regular
# files only: a FIFO has nothing to flush (fsync fails on a pipe), while the
# regular file behind the link is flushed.
mkfifo fifo.np2.sam
cat fifo.np2.sam > fifo.np2.got &
cat_pid=$!
rc=0
mpi 2 fifo.np2 BWA_MEM3_MPI_FSYNC=1 -- -t 2 -K "$KPE" -o fifo.np2.sam ref.fa r1.fq r2.fq || rc=$?
if [[ $rc -ne 0 ]]; then
    # A startup failure may never open the FIFO, leaving its reader blocked.
    reap_within "$cat_pid" 0 || true
    fail "fifo: exit status $rc" fifo.np2.err
fi
# A run that ended without opening the FIFO leaves its reader blocked too.
reap_rc=0
reap_within "$cat_pid" 30 || reap_rc=$?
[[ $reap_rc -ne 124 ]] || fail "fifo: the run ended without opening its output FIFO" fifo.np2.err
[[ $reap_rc -eq 0 ]] || fail "fifo: the reader of the FIFO failed"
same_as pe.ord.nopg fifo.np2.got "fifo: 2 ranks differ from one process" fifo.np2.err
summary_check fifo.np2 2 zero
settings_check fifo.np2 "rank 0 writes every batch to fifo.np2.sam;"
echo "PASS: fifo: 2 ranks write the single-process output to a FIFO, with BWA_MEM3_MPI_FSYNC=1"
# An input FIFO and an output FIFO served by one producer that writes a
# record, closes the input and only then reads the output: as in a single
# process, the input is opened before the output, or neither open returns.
head -n 4 r1.fq > one.fq
oracle one ref.fa one.fq
mkfifo fifoio.in.fq fifoio.out.sam
(
    cat one.fq > fifoio.in.fq
    cat fifoio.out.sam > fifoio.got
) &
producer=$!
rc=0
TIMEOUT_S=60 mpi 2 fifoio.np2 -- -t 2 -o fifoio.out.sam ref.fa fifoio.in.fq || rc=$?
if [[ $rc -ne 0 ]]; then
    # The producer's cat may still wait to open a FIFO: end it too.
    reap_within "$producer" 0 || true
    [[ $rc -ne 124 ]] || fail "fifoio: the run waited for its output FIFO before opening its input FIFO (timed out)" fifoio.np2.err
    fail "fifoio: exit status $rc" fifoio.np2.err
fi
reap_rc=0
reap_within "$producer" 30 || reap_rc=$?
[[ $reap_rc -ne 124 ]] || fail "fifoio: the run ended without opening both FIFOs" fifoio.np2.err
[[ $reap_rc -eq 0 ]] || fail "fifoio: the producer failed"
same_as one.ord.nopg fifoio.got "fifoio: 2 ranks differ from one process" fifoio.np2.err
echo "PASS: fifoio: an input FIFO is opened before an output FIFO, as in a single process"
echo "an older file" > link.target
ln -s link.target link.np2.sam
mpi 2 link.np2 BWA_MEM3_MPI_FSYNC=1 -- -t 2 -K "$KPE" -o link.np2.sam ref.fa r1.fq r2.fq || fail "link: exit status $?" link.np2.err
same_as pe.ord.nopg link.target "link: the file behind the link is not the single-process output" link.np2.err
[[ -L link.np2.sam ]] || fail "link: the link was replaced"
summary_check link.np2 2 zero
settings_check link.np2 "rank 0 writes every batch to link.np2.sam;"
echo "PASS: link: 2 ranks write the single-process output through a link, which stays"
leg devstdout pe "2" any BWA_MEM3_MPI_FSYNC=1 -- -K "$KPE" -o /dev/stdout ref.fa r1.fq r2.fq
# Malformed settings: each is reported, and its default used (an in-range
# block that is not a power of two; a window and an fsync out of range).
leg badknobs pe "2" zero BWA_MEM3_MPI_OUT_BLOCK=100000 BWA_MEM3_MPI_WINDOW=0 BWA_MEM3_MPI_FSYNC=2 -- \
    -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq
settings_check badknobs.np2 "window 6 batches; output block 1048576 bytes; fsync off"
for w in "BWA_MEM3_MPI_OUT_BLOCK=100000 is not a power of two" "BWA_MEM3_MPI_WINDOW=0 is not a number of batches" \
    "BWA_MEM3_MPI_FSYNC=2 is not 0 or 1"; do
    grep -aqF "[W::mpi] $w" badknobs.np2.err || fail "badknobs: no warning '$w'" badknobs.np2.err
done
echo "PASS: malformed BWA_MEM3_MPI_* settings are reported and their defaults used"
# The settings are rank 0's alone: set on rank 0 only, they still reach rank 1
# (which then writes 64 KiB blocks itself) and are not a difference between
# the ranks' environments.
with_timeout "$TIMEOUT_S" "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} \
    -np 1 env BWA_MEM3_MPI_OUT_BLOCK=65536 "$BWA_MEM3_MPI" mem -t 2 -K "$KPE" -o rootonly.np2.sam ref.fa r1.fq r2.fq : \
    -np 1 "$BWA_MEM3_MPI" mem -t 2 -K "$KPE" -o rootonly.np2.sam ref.fa r1.fq r2.fq \
    < /dev/null > rootonly.np2.out 2> rootonly.np2.err || fail "rootonly: exit status $?" rootonly.np2.err
same_as pe.ord.nopg rootonly.np2.sam "rootonly: 2 ranks differ from one process" rootonly.np2.err
summary_check rootonly.np2 2 some
echo "PASS: rootonly: a setting given to rank 0 alone reaches every rank"

# --- 6. sliced batches ------------------------------------------------------------------
oracle sliced -K "$KPE" --cohort-slices 3 ref.fa r1.fq r2.fq
leg sliced sliced "2" any BWA_MEM3_COHORT_SLICE_ALL=1 -- -K "$KPE" --cohort-slices 3 -o @OUT@ ref.fa r1.fq r2.fq
grep -aq '(cohort slice)$' sliced.np2.err || fail "sliced: rank 0 read no batch in slices" sliced.np2.err

# --- 7. non-vacuity -----------------------------------------------------------------------
oracle otherk -K 300000 ref.fa r1.fq r2.fq
if cmp -s pe.ord.nopg otherk.ord.nopg; then
    fail "another -K writes the same output on this fixture: batch borders would go unchecked"
fi
echo "PASS: another -K writes other output on this fixture, so batch borders matter"

# --- 8. refusals and failures -------------------------------------------------------------
# Launch <tag> on 2 ranks with rank 1's command run by <rank 1 prefix> (an
# `env` or a `cd`): mpmd <tag> <rank 1 prefix...> -- <mem args...>. The
# status is in $rc.
mpmd() {
    local tag=$1 pre=()
    shift
    while [[ $1 != -- ]]; do
        pre+=("$1")
        shift
    done
    shift
    rc=0
    with_timeout "$TIMEOUT_S" "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} \
        -np 1 "$BWA_MEM3_MPI" mem "$@" : \
        -np 1 "${pre[@]}" "$BWA_MEM3_MPI" mem "$@" \
        < /dev/null > "$tag.out" 2> "$tag.err" || rc=$?
}
refusal() { # <tag>: a non-zero status that is not a timeout
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "$1: exit status $rc, expected a refusal" "$1.err"
}
no_tmp() { # <tag> [dir]
    if ls "${2:-.}"/*.mpi-tmp.* > /dev/null 2>&1; then fail "$1: a temporary output file was left"; fi
}
# A prefix that runs a launched command in another directory, with the same
# argv. The single quotes are deliberate: sh expands "$0" and "$@".
# shellcheck disable=SC2016
in_dir=(sh -c 'cd "$0" && exec "$@"')

refused() { # <tag> <message> <mem args...>
    local tag=$1 want=$2 rc=0
    shift 2
    mpi 2 "$tag" -- -t 2 -o "$tag.sam" ref.fa "$@" || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "$tag: exit status $rc, expected a refusal" "$tag.err"
    [[ $(grep -acxF "ERROR: $want; run it as a single process" "$tag.err") -eq 1 ]] \
        || fail "$tag: not exactly one 'ERROR: $want; run it as a single process' line" "$tag.err"
    # Every rank refused alike and rank 0 said why, so no other rank prints
    # lines of its own (its banner and progress, as an unexpected end would).
    if grep -aq '^\[rank [1-9]' "$tag.err"; then fail "$tag: a rank other than 0 printed its own lines" "$tag.err"; fi
}
refused refuse.bam "--bam cannot be split over several processes" --bam=0 r1.fq r2.fq
refused refuse.meth "--meth cannot be split over several processes" --meth r1.fq r2.fq
refused refuse.legacy "--legacy-reader cannot be split over several processes" --legacy-reader r1.fq r2.fq
printf 'RGID,Read1File,Read2File\nx,r1.fq,r2.fq\n' > rows.csv
refused refuse.list "--fastq-list cannot be split over several processes" --fastq-list rows.csv
echo "PASS: --bam, --meth, --fastq-list and --legacy-reader are refused on 2 ranks, by rank 0's message alone"

carry_warning="[W::main_mem] this run's mate-concordant chain cap"
mpi 2 fast.noI -- -t 2 -K "$KPE" --fast -o fast.noI.sam ref.fa r1.fq r2.fq || fail "fast.noI: exit status $?" fast.noI.err
grep -aqF "$carry_warning" fast.noI.err || fail "fast.noI: no warning that the output may differ" fast.noI.err
echo "PASS: --fast without -I runs on 2 ranks, with a warning that its output may differ"
oracle fastI -K "$KPE" --fast -I 300,30 ref.fa r1.fq r2.fq
leg fastI fastI "2" any -- -K "$KPE" --fast -I 300,30 -o @OUT@ ref.fa r1.fq r2.fq
oracle fast -K "$KPE" --fast ref.fa r1.fq r2.fq
leg fast fast "1" any -- -K "$KPE" --fast -o @OUT@ ref.fa r1.fq r2.fq
if grep -aqF "$carry_warning" fastI.np2.err fast.np1.err; then fail "--fast -I or one rank warned that the output may differ"; fi

# Input a single process refuses: the run stops with the same words, and an
# existing output is left as it was.
printf '@HD\tVN:1.6\n@SQ\tSN:chrT\tLN:60000\nq\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n' > in.sam
head -n 31996 r2.fq > short2.fq # one record short
bad_input() {                   # <tag> <expected message> <reads...>
    local tag=$1 want=$2 rc=0
    shift 2
    "$BWA_MEM3" mem -t 2 -K "$KPE" ref.fa "$@" > "$tag.ord.sam" 2> "$tag.ord.err" || rc=$?
    [[ $rc -eq 1 ]] || fail "$tag: the single process exited $rc, expected 1" "$tag.ord.err"
    grep -qF -- "$want" "$tag.ord.err" || fail "$tag: the single process printed no '$want'" "$tag.ord.err"
    echo 'keep me' > "$tag.sam"
    rc=0
    mpi 2 "$tag" -- -t 2 -K "$KPE" -o "$tag.sam" ref.fa "$@" || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "$tag: exit status $rc, expected a prompt failure" "$tag.err"
    grep -aqF -- "$want" "$tag.err" || fail "$tag: no '$want'" "$tag.err"
    [[ $(cat "$tag.sam") == 'keep me' ]] || fail "$tag: the existing output was changed"
    if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail "$tag: a temporary output file was left"; fi
}
bad_input insam "input \`in.sam' is SAM, not FASTQ or FASTA. Convert it with samtools" in.sam
bad_input uneven2 "the 2nd file has fewer sequences: it holds 7999" r1.fq short2.fq
bad_input uneven1 "the 1st file has fewer sequences: it holds 7999" short2.fq r1.fq
echo "PASS: SAM input and files with different numbers of reads stop a 2-rank run as they stop a single process"

rc=0
mpi 2 missing -- -t 2 -K "$KPE" -o missing.sam ref.fa r1.fq no_such_r2.fq || rc=$?
[[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "missing: exit status $rc, expected a prompt failure" missing.err
grep -aq 'no_such_r2.fq' missing.err || fail "missing: the error does not name the missing file" missing.err
[[ ! -e missing.sam ]] || fail "missing: an output file was left"
echo "PASS: a missing read 2 stops a 2-rank run"

# An empty -o name is refused before anything is aligned, as a single process
# refuses it.
rc=0
mpi 2 emptyo -- -t 2 -K "$KPE" -o "" ref.fa r1.fq r2.fq || rc=$?
[[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "emptyo: exit status $rc, expected a refusal" emptyo.err
[[ $(grep -acxF "Error: can't open  output file" emptyo.err) -eq 1 ]] || fail "emptyo: not exactly one 'can't open' line" emptyo.err
if grep -aq 'M::mem_process_seqs\] Processed' emptyo.err; then fail "emptyo: a rank aligned before the refusal" emptyo.err; fi
no_tmp emptyo
echo "PASS: an empty -o name is refused before any alignment"

# A launcher that says it started 2 processes while MPI sees one (a launcher
# from another MPI library, whose processes each come up as a rank 0 of 1)
# stops before the output is opened. MV2_COMM_WORLD_SIZE belongs to another
# MPICH-derived library, so neither Open MPI nor MPICH reads it, and setting
# it changes nothing else.
rc=0
mpi 1 launchsize MV2_COMM_WORLD_SIZE=2 -- -t 2 -K "$KPE" -o launchsize.sam ref.fa r1.fq r2.fq || rc=$?
[[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "launchsize: exit status $rc, expected a refusal" launchsize.err
grep -aqF "ERROR: the launcher started 2 processes (MV2_COMM_WORLD_SIZE=2), but the MPI library sees this one alone" \
    launchsize.err || fail "launchsize: no ERROR naming MV2_COMM_WORLD_SIZE=2" launchsize.err
[[ ! -e launchsize.sam ]] || fail "launchsize: an output file was made"
no_tmp launchsize
echo "PASS: a launcher that started more processes than MPI sees stops the run, naming its variable, with no output"

# A rank with another batch size (rank 1 alone has BWA_MEM3_CHUNK_CAP): refused
# at the start, naming the variable; the existing output must survive.
echo "keep me" > keep.sam
rc=0
with_timeout "$TIMEOUT_S" "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} \
    -np 1 env BWA_MEM3_CHUNK_CAP= "$BWA_MEM3_MPI" mem -t 2 -o keep.sam ref.fa r1.fq r2.fq : \
    -np 1 env BWA_MEM3_CHUNK_CAP=100000 "$BWA_MEM3_MPI" mem -t 2 -o keep.sam ref.fa r1.fq r2.fq \
    < /dev/null > cap.out 2> cap.err || rc=$?
refusal cap
grep -aqF "ERROR: rank 1 was not started as rank 0 was" cap.err || fail "cap: no error naming rank 1" cap.err
grep -aqF "environment: item 1: this process has BWA_MEM3_CHUNK_CAP=100000, rank 0 has BWA_MEM3_CHUNK_CAP=" cap.err \
    || fail "cap: the error does not name BWA_MEM3_CHUNK_CAP" cap.err
grep -aq 'M::mem_process_seqs\] Processed' pe.np2.err || fail "cap: the batch-aligned line this leg looks for is not printed" pe.np2.err
if grep -aq 'M::mem_process_seqs\] Processed' cap.err; then fail "cap: a rank aligned before the check" cap.err; fi
[[ $(cat keep.sam) == "keep me" ]] || fail "cap: the existing output file was changed"
no_tmp cap
echo "PASS: a rank with another batch size stops the run, naming its variable, and leaves the output as it was"

# A bwa-mem3 variable set for rank 1 only (one a launcher did not forward):
# refused at the start, before the index is loaded, and nothing is written
# to standard output, not even the header.
mpmd envd env BWA3_MPI_IDENTITY_PROBE=1 -- -t 2 -K "$KPE" ref.fa r1.fq r2.fq
refusal envd
grep -aqE "^ERROR: rank 1 was not started as rank 0 was, .*: environment: item [0-9]+: this process has BWA3_MPI_IDENTITY_PROBE=1, rank 0 has " envd.err \
    || fail "envd: the error does not name the variable" envd.err
grep -aq '^\* Entering FMI_search' pe.np2.err || fail "envd: the index-loading line this leg looks for is not printed" pe.np2.err
if grep -aq '^\* Entering FMI_search' envd.err; then fail "envd: the index was loaded before the check" envd.err; fi
[[ ! -s envd.out ]] || fail "envd: a refused run wrote to standard output: $(head -c 80 envd.out)"
no_tmp envd
echo "PASS: a bwa-mem3 variable set on one rank only stops the run at the start, naming it, with no output"

# Another reference under the same name on rank 1 (its working directory is
# another one): with another contig name, the header differs; with one base
# substituted, only the sequence does. Refused once the index is loaded,
# before anything is opened or written: the header leg writes to a link to
# an existing file, which a single process would open in place, and the
# index leg to standard output.
echo "keep me too" > keep.target
ln -s keep.target keep.link
for kind in header index permutation; do
    mkdir "$kind.dir"
    ln -s ../r1.fq ../r2.fq "$kind.dir/"
done
sed 's/^>chrT/>chrU/' ref.fa > header.dir/ref.fa
awk 'NR == 2 { c = substr($0, 1, 1); $0 = (c == "A" ? "C" : "A") substr($0, 2) } { print }' ref.fa > index.dir/ref.fa
cmp -s ref.fa header.dir/ref.fa && fail "header: the contig was not renamed"
cmp -s ref.fa index.dir/ref.fa && fail "index: no base was substituted"
awk 'NR == 2 { a = substr($0, 1, 4); b = substr($0, 5, 4); if (a == b || (a b) ~ /[^ACGT]/) exit 1; $0 = b a substr($0, 9) } { print }' \
    ref.fa > permutation.dir/ref.fa || fail 'permutation: first two packed bytes are not distinct ACGT words'
for kind in header index permutation; do
    (cd "$kind.dir" && "$BWA_MEM3" index ref.fa 2> index.err) || fail "$kind: index" "$kind.dir/index.err"
    out=()
    [[ $kind == header ]] && out=(-o keep.link)
    mpmd "$kind" "${in_dir[@]}" "$kind.dir" -- -t 2 -K "$KPE" ${out[@]+"${out[@]}"} ref.fa r1.fq r2.fq
    refusal "$kind"
    [[ $(cat keep.target) == "keep me too" ]] || fail "$kind: the file behind the -o link was changed"
    [[ ! -e $kind.dir/keep.link ]] || fail "$kind: rank 1 created an output file"
    [[ ! -s $kind.out ]] || fail "$kind: a refused run wrote to standard output: $(head -c 80 "$kind.out")"
    no_tmp "$kind"
    no_tmp "$kind" "$kind.dir"
done
grep -aqE "^ERROR: rank 1 was not started as rank 0 was, .*: header_hash: " header.err \
    || fail "header: the error does not name the header" header.err
grep -aqE "^ERROR: rank 1 was not started as rank 0 was, .*: index_hash: " index.err \
    || fail "index: the error does not name the index" index.err
grep -aqE "^ERROR: rank 1 was not started as rank 0 was, .*: index_hash: " permutation.err \
    || fail 'permutation: equal-sum reordered reference was not rejected' permutation.err
if ! cmp -s ref.fa.ann permutation.dir/ref.fa.ann || ! cmp -s ref.fa.amb permutation.dir/ref.fa.amb; then
    fail 'permutation: reference metadata changed'
fi
cmp -s ref.fa.pac permutation.dir/ref.fa.pac && fail 'permutation: packed reference did not change'
for prefix in ref.fa permutation.dir/ref.fa; do
    od -An -t u1 "$prefix.pac" | tr -s '[:space:]' '\n' | sort -n > "$prefix.byte-counts"
done
cmp -s ref.fa.byte-counts permutation.dir/ref.fa.byte-counts || fail 'permutation: packed-byte multiset changed'
echo "PASS: a rank with another reference under the same name stops the run, naming the header or the index"
# The same reference with another reference's seed index (.bwt.2bit.64, built
# from index.dir's one-base substitution, so of the same length): the packed
# sequence and contigs agree, and only the seed index sample tells them apart.
mkdir seedidx.dir
ln -s ../r1.fq ../r2.fq seedidx.dir/
cp ref.fa ref.fa.amb ref.fa.ann ref.fa.pac seedidx.dir/
cp index.dir/ref.fa.bwt.2bit.64 seedidx.dir/
cmp -s ref.fa.bwt.2bit.64 seedidx.dir/ref.fa.bwt.2bit.64 && fail "seedidx: the seed indexes do not differ"
mpmd seedidx "${in_dir[@]}" seedidx.dir -- -t 2 -K "$KPE" ref.fa r1.fq r2.fq
refusal seedidx
[[ ! -s seedidx.out ]] || fail "seedidx: a refused run wrote to standard output: $(head -c 80 seedidx.out)"
grep -aqE "^ERROR: rank 1 was not started as rank 0 was, .*: seed_index_sample: " seedidx.err \
    || fail "seedidx: the error does not name the seed index" seedidx.err
no_tmp seedidx
echo "PASS: a rank with another reference's seed index of the same size stops the run, naming it"

# Different nucleotide alphabets can have identical complete suffix ordering.
# Counts must contribute even when every sampled SA value and the sentinel agree.
mkdir alphabet.root alphabet.other alphabet.peer
for spec in 'alphabet.root A' 'alphabet.other C'; do
    read -r dir base <<< "$spec"
    awk -v base="$base" 'BEGIN { print ">ref"; for (i = 0; i < 1000; ++i) printf "%s", base; print "" }' > "$dir/ref.fa"
    "$BWA_MEM3" index "$dir/ref.fa" > /dev/null 2> "$dir/index.err" || fail "$dir: index"
done
cp alphabet.root/ref.fa alphabet.root/ref.fa.ann alphabet.root/ref.fa.amb alphabet.root/ref.fa.pac alphabet.peer/
cp alphabet.other/ref.fa.bwt.2bit.64 alphabet.peer/
for mate in 1 2; do
    awk -v mate="$mate" 'BEGIN {
        for (i = 0; i < 8; ++i) {
            printf "@alpha%d/%d\n", i, mate
            for (j = 0; j < 100; ++j) printf "A"
            print "\n+"
            for (j = 0; j < 100; ++j) printf "I"
            print ""
        }
    }' > "alphabet.root/r$mate.fq"
    cp "alphabet.root/r$mate.fq" "alphabet.peer/r$mate.fq"
done
(
    # Another insert-size file behind the same name.
    mkdir insdir.dir
    for f in ref.fa* r1.fq r2.fq; do ln -s "../$f" insdir.dir/; done
    awk -F '\t' -v OFS='\t' '$1 == "FR" { $3 = $3 + 7 } { print }' ins.tsv > insdir.dir/ins.tsv
    if cmp -s ins.tsv insdir.dir/ins.tsv; then fail "insdir: the insert-size files do not differ"; fi
    mpmd insdir "${in_dir[@]}" insdir.dir -- -t 2 -K "$KPE" --insert-size-file ins.tsv ref.fa r1.fq r2.fq
    refusal insdir
    grep -aqE '^ERROR: rank 1 was not started as rank 0 was, .*: insert_size: ' insdir.err \
        || fail "insdir: the error does not name the insert sizes" insdir.err
    [[ ! -s insdir.out ]] || fail "insdir: a refused run wrote output"
)
echo "PASS: a rank with another insert-size file under the same name stops the run, naming it"
(
    cd alphabet.root
    mpmd alphabet "${in_dir[@]}" ../alphabet.peer -- -t 2 -K 1000 ref.fa r1.fq r2.fq
    refusal alphabet
    grep -aqE '^ERROR: rank 1 was not started as rank 0 was, .*: seed_index_sample: ' alphabet.err \
        || fail "alphabet: identical SA ordering hid different nucleotide content" alphabet.err
    [[ ! -s alphabet.out ]] || fail "alphabet: a refused run wrote output"
    no_tmp alphabet
)
echo "PASS: identical suffix ordering does not hide different seed-index nucleotide content"

# Loaded metadata must agree even when identical -H @SQ records hide it.
mkdir metadata.root
awk '!/^>/ { s = s $0; if (length(s) >= 1200) { s = substr(s, 1, 1200); print ">chrA rootannotation\n" s "\n>chrB rootannotation\n" s "\n>alt1\n" substr(s, 1, 400) "\n>alt2\n" substr(s, 401, 400); exit } }' ref.fa > metadata.root/ref.fa
"$BWA_MEM3" index metadata.root/ref.fa 2> metadata.index.err || fail 'metadata fixture index' metadata.index.err
printf 'alt1\t0\tchrA\t1\t60\t400M\nalt2\t0\tchrB\t401\t60\t400M\n' > metadata.root/ref.fa.alt
printf 'chrA\t0\t400\n' > metadata.root/exclude.bed
printf '@SQ\tSN:chrA\tLN:1200\n@SQ\tSN:chrB\tLN:1200\n@SQ\tSN:alt1\tLN:400\n@SQ\tSN:alt2\tLN:400\n' > metadata.root/header.sam
ln -s ../r1.fq metadata.root/r1.fq
for kind in name annotation classification projection exclusion; do
    dir="metadata.$kind"
    mkdir "$dir"
    cp metadata.root/ref.fa metadata.root/ref.fa.* metadata.root/header.sam metadata.root/exclude.bed "$dir/"
    ln -s ../r1.fq "$dir/r1.fq"
    case $kind in
        name) sed 's/chrA/chrZ/' metadata.root/ref.fa.ann > "$dir/ref.fa.ann" ;;
        annotation) sed 's/rootannotation/rankannotation/g' metadata.root/ref.fa.ann > "$dir/ref.fa.ann" ;;
        classification) printf 'chrB\n' >> "$dir/ref.fa.alt" ;;
        projection) awk 'BEGIN { FS = OFS = "\t" } $1 == "alt1" { $3 = "chrB" } { print }' metadata.root/ref.fa.alt > "$dir/ref.fa.alt" ;;
        exclusion) printf 'chrB\t400\t800\n' > "$dir/exclude.bed" ;;
    esac
    (
        cd metadata.root
        extra=()
        case $kind in
            annotation) extra=(-V) ;;
            projection) extra=(--alt-project keep-alt) ;;
            exclusion) extra=(--alt-project keep-alt --alt-project-exclude-bed exclude.bed) ;;
        esac
        echo 'keep root metadata output' > keep.meta.sam
        echo 'keep peer metadata output' > "../$dir/keep.meta.sam"
        mpmd "meta.$kind" "${in_dir[@]}" "../$dir" -- -t 2 -K "$KSE" -H header.sam \
            ${extra[@]+"${extra[@]}"} -o keep.meta.sam ref.fa r1.fq
        refusal "meta.$kind"
        grep -aqE '^ERROR: rank 1 was not started as rank 0 was, .*: index_hash: ' "meta.$kind.err" \
            || fail "metadata $kind: not an index metadata refusal" "meta.$kind.err"
        [[ $(cat keep.meta.sam) == 'keep root metadata output' && $(cat "../$dir/keep.meta.sam") == 'keep peer metadata output' ]] \
            || fail "metadata $kind: an existing destination was changed"
        [[ ! -s meta.$kind.out ]] || fail "metadata $kind: refusal wrote to stdout"
        no_tmp "meta.$kind"
        no_tmp "meta.$kind" "../$dir"
    ) || fail "metadata $kind consistency check"
done
# The same loaded metadata on both ranks is accepted and is the single-process
# output, so the refusals above do not refuse every -V/-H/ALT configuration.
mkdir metadata.same
cp metadata.root/ref.fa metadata.root/ref.fa.* metadata.root/header.sam metadata.root/exclude.bed metadata.same/
ln -s ../r1.fq metadata.same/r1.fq
(
    cd metadata.root
    args=(-t 2 -K "$KSE" -V -H header.sam --alt-project keep-alt --alt-project-exclude-bed exclude.bed ref.fa r1.fq)
    "$BWA_MEM3" mem "${args[@]}" > meta.same.ord.sam 2> meta.same.ord.err || fail 'metadata same: single-process run' meta.same.ord.err
    strip_pg meta.same.ord.sam > meta.same.ord.nopg
    mpmd meta.same "${in_dir[@]}" ../metadata.same -- "${args[@]}"
    [[ $rc -eq 0 ]] || fail "metadata same: exit status $rc" meta.same.err
    same_as meta.same.ord.nopg meta.same.out 'metadata same: 2 ranks differ from one process' meta.same.err
    busy=$(awk '/^\[M::mpi\] rank 1 of 2 aligned/ { print $7 }' meta.same.err)
    [[ -n $busy && $busy -gt 0 ]] || fail 'metadata same: rank 1 aligned nothing' meta.same.err
) || fail 'metadata same configuration'
echo 'PASS: loaded names, annotations, ALT classification/projection and effective BED exclusions agree before output; the same configuration runs'

# Rank 1 cannot see the -o file rank 0 creates (its working directory is
# another one, as a node without the shared file system would be): after a
# wait, rank 0 writes the whole output, which is the single-process output.
mkdir blind.dir
ln -s ../ref.fa ../r1.fq ../r2.fq blind.dir/
for f in ref.fa.*; do ln -s "../$f" blind.dir/; done
mpmd blind.np2 "${in_dir[@]}" blind.dir -- -t 2 -K "$KPE" -o blind.np2.sam ref.fa r1.fq r2.fq
[[ $rc -eq 0 ]] || fail "blind: exit status $rc" blind.np2.err
same_as pe.ord.nopg blind.np2.sam "blind: 2 ranks differ from one process" blind.np2.err
summary_check blind.np2 2 zero
grep -aqF "[W::mpi] 1 of 2 ranks could not verify the shared output file blind.np2.sam.mpi-tmp." blind.np2.err \
    || fail "blind: no warning that rank 1 could not open the output" blind.np2.err
settings_check blind.np2 "rank 0 writes every batch to blind.np2.sam.mpi-tmp."
no_tmp blind
no_tmp blind blind.dir
echo "PASS: blind: when a rank cannot open the -o file, rank 0 writes the single-process output"

# Same pathname, different actual file: opening it is not proof of sharing.
# Start with exactly the same SAM header as a successful run, so comparing
# header bytes alone would also accept the unrelated file. No peer writes may
# happen until its retained descriptor reads this run's fresh marker.
# shellcheck disable=SC2016 # The launched shell expands its PID and argv.
plant_peer='prefix=$1; kind=$2; shift 2; name="blind.dir/$prefix.mpi-tmp.$$"; printf "%s\n" "$name" > identity.candidate; case $kind in file) cp identity.template "$name";; fifo) mkfifo "$name";; link) ln -s /dev/null "$name";; esac; exec "$@"'
# planted <tag> <np> <path> <prefix> <kind>: rank 0 plants a <kind> named as
# its temporary output would be (from <prefix>) in blind.dir, where the last
# rank runs; with 3 ranks, rank 1 shares rank 0's directory. The run must
# fall back to rank 0 alone, warn with the last rank's own reason (not the
# missing-path timeout, which would mean it never looked at the planted
# object), equal the single-process output with no NUL holes, and leave the
# planted object as it was.
planted() {
    local tag=$1 np=$2 path=$3 prefix=$4 kind=$5 last=$(($2 - 1)) reason candidate
    local run=("$BWA_MEM3_MPI" mem -t 2 -K "$KPE" -o "$path" ref.fa r1.fq r2.fq) same=()
    [[ $np -eq 3 ]] && same=(: -np 1 env BWA_MEM3_MPI_OUT_BLOCK=65536 "${run[@]}")
    rc=0
    with_timeout "$TIMEOUT_S" "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} \
        -np 1 env BWA_MEM3_MPI_OUT_BLOCK=65536 sh -c "$plant_peer" sh "$prefix" "$kind" "${run[@]}" \
        ${same[@]+"${same[@]}"} : \
        -np 1 env BWA_MEM3_MPI_OUT_BLOCK=65536 "${in_dir[@]}" blind.dir "${run[@]}" \
        < /dev/null > "$tag.out" 2> "$tag.err" || rc=$?
    [[ $rc -eq 0 ]] || fail "$tag: exit status $rc, expected safe fallback" "$tag.err"
    settings_check "$tag" 'rank 0 writes every batch to '
    settings_check "$tag" "renamed to $path at the end"
    case $kind in
        file) reason="(rank $last: a different file with the same name, or not yet visible)" ;;
        fifo) reason="(rank $last: not a regular file)" ;;
        link) reason="(rank $last: the path is a symbolic link)" ;;
    esac
    grep -aqF "[W::mpi] 1 of $np ranks could not verify the shared output file" "$tag.err" \
        || fail "$tag: no warning that 1 of $np ranks could not verify" "$tag.err"
    grep -aqF "$reason" "$tag.err" || fail "$tag: the warning does not say $reason" "$tag.err"
    if grep -aqF 'No such file' "$tag.err"; then fail "$tag: rank $last never found the planted $kind" "$tag.err"; fi
    summary_check "$tag" "$np" zero
    strip_pg "$path" > "$tag.nopg"
    cmp -s pe.ord.nopg "$tag.nopg" || fail "$tag: safe fallback is not byte-identical" "$tag.err"
    tr -d '\000' < "$path" > "$tag.nonul"
    cmp -s "$path" "$tag.nonul" || fail "$tag: published output has NUL holes"
    candidate=$(cat identity.candidate)
    case $kind in
        file) cmp -s identity.template "$candidate" || fail "$tag: unrelated file was modified" ;;
        fifo) [[ -p $candidate ]] || fail "$tag: unrelated FIFO was replaced" ;;
        link) [[ -L $candidate && $(readlink "$candidate") == /dev/null ]] || fail "$tag: unrelated link was replaced" ;;
    esac
    rm "$candidate"
    no_tmp "$tag"
    no_tmp "$tag" blind.dir
}
for shape in normal compact; do
    path=identity.sam
    prefix=$path
    if [[ $shape == compact ]]; then
        path=$longname
        prefix=bwa-mem3
    fi
    mpi 2 "identity.control.$shape" BWA_MEM3_MPI_OUT_BLOCK=65536 -- -t 2 -K "$KPE" -o "$path" ref.fa r1.fq r2.fq \
        || fail "identity control $shape: launch failed" "identity.control.$shape.err"
    summary_check "identity.control.$shape" 2 some
    grep '^@' "$path" > identity.template
    printf 'foreign file: leave untouched\n' >> identity.template
    for kind in file fifo link; do
        planted "identity.$shape.$kind" 2 "$path" "$prefix" "$kind"
    done
done
# Three ranks: rank 1 shares rank 0's directory and verifies, rank 2 finds an
# unrelated file of the same name. One unverifiable peer is enough: rank 0
# writes everything, and rank 1, which aligned batches, writes none of them.
grep '^@' pe.ord.sam > identity.template
printf 'foreign file: leave untouched\n' >> identity.template
planted identity.mixed.np3 3 identity.sam identity.sam file
busy=$(awk '/^\[M::mpi\] rank 1 of 3 aligned/ { print $7 }' identity.mixed.np3.err)
[[ -n $busy && $busy -gt 0 ]] || fail 'identity.mixed.np3: rank 1 aligned nothing, so writing nothing proves nothing' identity.mixed.np3.err
echo 'PASS: ordinary/compact same-named unrelated files, FIFOs and links, and one unverifiable peer of two, use byte-identical root-only output without peer writes'

# A failure on rank 1 alone (its working directory has no index) is printed
# once, with the rank and the hint that follows the error, and leaves no
# output.
mkdir noref.dir
ln -s ../r1.fq ../r2.fq noref.dir/
mpmd rank1 "${in_dir[@]}" noref.dir -- -t 2 -o rank1.sam ref.fa r1.fq r2.fq
[[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "rank1: exit status $rc, expected a failure" rank1.err
grep -aE '^\[rank 1\] .*ref\.fa' rank1.err > rank1.lines || fail "rank1: no error from rank 1 naming its reference" rank1.err
grep -aq '^\[rank 1\] The index may be incomplete' rank1.err || fail "rank1: the hint after rank 1's error was not printed" rank1.err
[[ -z $(grep -a '^\[rank 1\] ' rank1.err | sort | uniq -d) ]] || fail "rank1: an error line of rank 1 was printed twice" rank1.err
if grep -aqE '^\[rank 1\] (Executing in|\[M::|\* )' rank1.err; then fail "rank1: rank 1's banner or progress was printed" rank1.err; fi
[[ $(grep -ac '^Executing in' rank1.err) -eq 1 ]] || fail "rank1: not exactly one banner" rank1.err
[[ ! -e rank1.sam && ! -e noref.dir/rank1.sam ]] || fail "rank1: an output file was left"
no_tmp rank1
no_tmp rank1 noref.dir
echo "PASS: a failure on rank 1 alone is printed with its rank, without its banner or progress"

# A `<cmd` input whose command fails: the run stops with main_mem's message,
# once, and leaves no output.
rc=0
mpi 2 cmdfail -- -t 2 -K "$KSE" -o cmdfail.sam ref.fa "<false" || rc=$?
refusal cmdfail
[[ $(grep -acxF "ERROR: input command \`<false' exited with status 1" cmdfail.err) -eq 1 ]] \
    || fail "cmdfail: not exactly one line naming the failed command" cmdfail.err
[[ ! -e cmdfail.sam ]] || fail "cmdfail: an output file was left"
no_tmp cmdfail
echo "PASS: a failed \`<cmd' input stops a 2-rank run with main_mem's message"

# --- chr22 (optional) ------------------------------------------------------------------------
if [[ -n ${CHR22_FA:-} && -n ${CHR22_SIM_DIR:-} ]]; then
    # Taken from the caller's directory, like the binaries (every launch runs
    # in $OUT_DIR); CALLER_PWD is where the script started.
    [[ $CHR22_FA == /* ]] || CHR22_FA=$CALLER_PWD/$CHR22_FA
    [[ $CHR22_SIM_DIR == /* ]] || CHR22_SIM_DIR=$CALLER_PWD/$CHR22_SIM_DIR
    oracle chr22 -K 1000000 "$CHR22_FA" "$CHR22_SIM_DIR/reads.r1.fastq.gz" "$CHR22_SIM_DIR/reads.r2.fastq.gz"
    leg chr22 chr22 "1 4" any -- -K 1000000 -o @OUT@ "$CHR22_FA" "$CHR22_SIM_DIR/reads.r1.fastq.gz" \
        "$CHR22_SIM_DIR/reads.r2.fastq.gz"
else
    echo "SKIP: chr22 leg (set CHR22_FA and CHR22_SIM_DIR)"
fi

completed=1
echo "PASS: mpi_identity"
