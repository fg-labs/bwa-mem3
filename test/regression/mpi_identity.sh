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
#   4. Input kinds at 3 ranks: gzip, read 1 plain with read 2 gzip and the
#      reverse, plain files (paired, and single-end) with
#      BWA_MEM3_MPI_INPUT=fed, and -p interleaved on rank 0's standard input
#      (SKIP when the launcher does not forward standard input); read 1 from a
#      FIFO at 2 ranks; gzip whose first member's extra field runs past the
#      reader's 18-byte sniff with no BC subfield, fed at 2 ranks where the
#      last rank has no copy (the reader starts it as BGZF, provisionally).
#      Plain files (legs 1 to 3) are read directly by every rank, as are BGZF
#      and indexed gzip below; other input is fed by rank 0.
#      From rank 0's stderr, each input
#      is read the way the leg expects, and rank 0 sent no input text when
#      every input is read directly (some when one is fed, on 2 or more
#      ranks). The last rank started in another directory, where a plain
#      input is missing (both inputs, each named), smaller (read 1; also as
#      rank 2 of 3), larger (read 2) or a FIFO, stops the run before any
#      alignment with one message naming BWA_MEM3_MPI_INPUT=fed and the
#      sizes (and ends a `<cmd` read 2's producer rank 0 started); where read 2 has the same size and names but other bases, the
#      rank stops the run at its first batch (the batch's checksum differs);
#      with BWA_MEM3_MPI_INPUT=fed that launch writes the single-process
#      output; a `<cmd` input is also checked at 2 ranks.
#      BGZF (written with bgzip; SKIP without it, a FAIL with
#      MPI_IDENTITY_REQUIRE_TOOLS=1), each batch entered at a block (bgzip's
#      blocks hold about 64 KiB of text, so batches start inside blocks): pairs
#      at 2 and 3 ranks and -p interleaved at 2, read directly by every rank;
#      read 1 BGZF with read 2 gzip; BGZF with BWA_MEM3_MPI_INPUT=fed; a rank
#      where the BGZF read 1 is missing stops the run. Same-size BGZF read 2
#      with valid block CRCs but different bases fails the batch checksum on
#      rank 1 without replacing an existing output; fed mode then matches.
#      BGZF blocks followed by a plain gzip member (a bgzip and a gzip output
#      joined), at 2 and 3 ranks: the reader hands the stream to its gzip
#      decoder at that member and the block walk stops there, so the input is
#      read directly up to it and across it within the batch that holds the
#      join, fed after it (rank 0 warns once for each input, also at -v 1, and
#      says where the block map ends only at -v 4), and the output is the
#      single process's. Two bgzip outputs joined, the second's first block
#      with a reserved header flag: the gzip decoder rejects that member, and
#      the run stops with the reader's error, as the single process does.
#      Ordinary gzip checkpoints at 1 to 4 ranks, real gzip-index dispatch in
#      both executables, per-input custom paths, mixed direct/fed inputs,
#      root-only sidecars and invalid/stale selectors with forced-fed bypass.
#      A gzip whose first member has a long extra field with no BC subfield
#      (which the reader opens as BGZF only until its first read) is read
#      through its default index and through an explicit one at 2 ranks.
#      With bgzip: same-size changed gzip must fail the decompressed batch CRC
#      without replacing output, even though its member trailers are valid.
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
#   6. Every batch read in slices (BWA_MEM3_COHORT_SLICE_ALL=1) at 2 ranks,
#      read directly and fed.
#   7. Non-vacuity: a single process with another -K writes other output on
#      this input (batch composition matters).
#   8. Refusals and failures, each under a timeout: --bam, --meth, --fastq-list
#      and --legacy-reader exit non-zero on 2 ranks with rank 0's message, once,
#      and no line of rank 1's own; SAM or BAM input and files with different numbers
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
#   MPICC, CXX    — C MPI wrapper and C++ compiler for test-only probes
#                   (defaults: mpicc, c++)
#   MPIRUN        — the launcher (default: mpirun)
#   MPIRUN_FLAGS  — its flags, split on spaces (e.g. "--oversubscribe --bind-to none")
#   MPI_IDENTITY_TIMEOUT — seconds per launch (default 180)
#   MPI_IDENTITY_REQUIRE_TOOLS — 1: a check that cannot run here (a launcher
#                   that does not forward standard input, no ldd or otool,
#                   no bgzip) is a FAIL, not a SKIP
#   BGZIP         — htslib's bgzip, for the BGZF legs (default: bgzip)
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
unset BWA_MEM3_MPI_GZIP_INDEX1 BWA_MEM3_MPI_GZIP_INDEX2
read -r -a MPIRUN_ARGS <<< "${MPIRUN_FLAGS:-}"
TIMEOUT_S=${MPI_IDENTITY_TIMEOUT:-180}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUT_DIR="$(mktemp -d "${TMPDIR:-/tmp}/bwamem3-mpi-identity.XXXXXX")"
# Absolute before the cd into it: with a relative TMPDIR the watchdog's marker
# and the exit trap's cleanup would resolve inside the scratch directory.
OUT_DIR=$(cd "$OUT_DIR" && pwd)
pipe_writer=""
on_exit() {
    local rc=$?
    if [[ -n $pipe_writer ]]; then kill "$pipe_writer" 2> /dev/null || true; fi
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

# input_check <tag> <np> <input 1> [<input 2>]: rank 0's stderr says how each
# input was read: `direct` (plain), `bgzf` (block entry), `indexed` (gzip
# checkpoint), or the reason it was fed, and how much input text rank 0
# sent: none when every input is read directly, some when one is fed and there
# are other ranks.
input_check() {
    local tag=$1 np=$2 i=0 how want line fed=0 sent
    shift 2
    for how in "$@"; do
        i=$((i + 1))
        if [[ $how == direct ]]; then
            want="read directly by every rank"
        elif [[ $how == bgzf ]]; then
            want="read directly by every rank (BGZF)"
        elif [[ $how == indexed ]]; then
            want="read directly by every rank (indexed gzip)"
        else
            want="fed by rank 0 ($how)"
            fed=1
        fi
        line=$(grep -aE "^\[M::mpi\] input $i \(.*\): (read directly|fed by)" "$tag.err") || fail "$tag: no line for input $i" "$tag.err"
        [[ $line == *"): $want" && $line != *$'\n'* ]] || fail "$tag: input $i is not '$want': $line" "$tag.err"
    done
    if grep -aq "^\[M::mpi\] input $((i + 1)) (" "$tag.err"; then fail "$tag: a line for input $((i + 1))" "$tag.err"; fi
    sent=$(awk '/^\[M::mpi\] rank 0 sent [0-9]+ bytes of input text to the other ranks$/ { print $5 }' "$tag.err")
    [[ -n $sent ]] || fail "$tag: no count of the input text rank 0 sent" "$tag.err"
    if [[ $fed == 0 ]]; then
        [[ $sent -eq 0 ]] || fail "$tag: rank 0 sent $sent bytes of input text, but every input is read directly" "$tag.err"
    elif [[ $np -ge 2 ]]; then
        [[ $sent -gt 0 ]] || fail "$tag: rank 0 sent no input text, but an input is fed" "$tag.err"
    fi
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
# Why rank 0 feeds an ordinary gzip input that has no checkpoint index.
NOINDEX="gzip has no checkpoint index; build one with bwa-mem3 gzip-index"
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
for np in 1 2 3 4; do input_check "pe.np$np" "$np" direct direct; done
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
input_check se.np3 3 direct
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
input_check gz.np3 3 "$NOINDEX" "$NOINDEX"
leg mixed pe "3" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq.gz
input_check mixed.np3 3 direct "$NOINDEX"
leg fed pe "3" any BWA_MEM3_MPI_INPUT=fed -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq
input_check fed.np3 3 BWA_MEM3_MPI_INPUT=fed BWA_MEM3_MPI_INPUT=fed
echo "PASS: plain files are read directly by every rank, and anything else, or BWA_MEM3_MPI_INPUT=fed, is fed by rank 0"

# A rank that cannot read a plain input itself, or whose copy differs: the
# last rank is started in another directory, where the (relative) read paths
# name other files. The reference and the output are named by absolute paths,
# so the command lines are the same.
# elsewhere <tag> <ranks started here> <the last rank's directory> <env of the others...> -- <mem args>
elsewhere() {
    local tag=$1 here=$2 dir=$3
    shift 3
    local envs=()
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    # shellcheck disable=SC2016 # the last rank's own shell expands $1 and $@
    with_timeout "$TIMEOUT_S" "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} \
        -np "$here" env ${envs[@]+"${envs[@]}"} "$BWA_MEM3_MPI" mem "$@" : \
        -np 1 sh -c 'cd "$1" && shift && exec "$@"' sh "$dir" "$BWA_MEM3_MPI" mem "$@" \
        < /dev/null > "$tag.out" 2> "$tag.err"
}
bytes() { echo $(($(wc -c < "$1"))); }
# away <tag> <ranks started here> <directory> <expected text after "...itself: ">: the
# run stops before any alignment with that error for the last rank alone, and
# leaves no output; a hang (the timeout) is a failure, not a refusal.
away() {
    local tag=$1 here=$2 dir=$3 want=$4 rc=0
    elsewhere "$tag" "$here" "$PWD/$dir" -- -t 2 -K "$KPE" -o "$PWD/$tag.sam" "$PWD/ref.fa" r1.fq r2.fq || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "$tag: exit status $rc, expected a refusal" "$tag.err"
    grep -aqxF "ERROR: rank $here cannot read its batches of the input itself: $want; set BWA_MEM3_MPI_INPUT=fed to have rank 0 send them" "$tag.err" \
        || fail "$tag: no error 'rank $here ... itself: $want; set BWA_MEM3_MPI_INPUT=fed ...'" "$tag.err"
    [[ $(grep -ac '^ERROR: rank [0-9]* cannot read its batches' "$tag.err") -eq 1 ]] \
        || fail "$tag: an error for a rank that can read the input" "$tag.err"
    if grep -aq 'M::mem_process_seqs\] Processed' "$tag.err"; then fail "$tag: a rank aligned before the check" "$tag.err"; fi
    [[ ! -e $tag.sam ]] || fail "$tag: an output file was left"
    if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail "$tag: a temporary output file was left"; fi
}
mkdir nofiles small larger fifo samesize
head -n 400 r1.fq > small/r1.fq
cp r2.fq small/r2.fq
cp r1.fq larger/r1.fq
cat r2.fq r2.fq > larger/r2.fq
mkfifo fifo/r1.fq
cp r2.fq fifo/r2.fq
cp r1.fq samesize/r1.fq
# read 2 of the same size and names, with A and C swapped in every sequence
awk 'NR % 4 == 2 { gsub(/A/, "x"); gsub(/C/, "A"); gsub(/x/, "C") } { print }' r2.fq > samesize/r2.fq
if [[ $(bytes samesize/r2.fq) -ne $(bytes r2.fq) ]] || cmp -s samesize/r2.fq r2.fq; then
    fail "samesize: the altered read 2 is not the same size with other content"
fi
away away.nofiles 1 nofiles "input 1 (\`r1.fq'): No such file or directory; input 2 (\`r2.fq'): No such file or directory"
away away.small 1 small "input 1 (\`r1.fq'): $(bytes small/r1.fq) bytes here, $(bytes r1.fq) on rank 0"
away away.larger 1 larger "input 2 (\`r2.fq'): $(bytes larger/r2.fq) bytes here, $(bytes r2.fq) on rank 0"
away away.fifo 1 fifo "input 1 (\`r1.fq'): not a regular file here"
away away.rank2 2 small "input 1 (\`r1.fq'): $(bytes small/r1.fq) bytes here, $(bytes r1.fq) on rank 0"
# A run refused after rank 0 opened its inputs ends a `<cmd` producer it never
# read: here input 2's, which writes read 2 and then sleeps (a duration made
# of this script's pid, so pgrep finds no other process). Without that, the
# producer would outlive the run.
producer="sleep 7$$"
rc=0
elsewhere away.cmd 1 "$PWD/nofiles" -- -t 2 -K "$KPE" -o "$PWD/away.cmd.sam" "$PWD/ref.fa" r1.fq \
    "<sh -c 'cat r2.fq; exec $producer'" || rc=$?
[[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "away.cmd: exit status $rc, expected a refusal" away.cmd.err
grep -aqF "ERROR: rank 1 cannot read its batches of the input itself: input 1 (\`r1.fq'): No such file or directory" away.cmd.err \
    || fail "away.cmd: no missing-input error for rank 1" away.cmd.err
# pgrep: 0 found, 1 none; anything else (or no pgrep) means it cannot tell.
left=0
ends_producer=", and ends a \`<cmd' input's producer"
if command -v pgrep > /dev/null; then
    for _ in 1 2 3 4 5 6 7 8 9 10; do
        prc=0
        pgrep -f "$producer" > /dev/null || prc=$?
        if [[ $prc -eq 0 ]]; then
            left=1
            break
        fi
        [[ $prc -eq 1 ]] || fail "away.cmd: pgrep could not list processes (status $prc)"
        sleep 0.2
    done
elif [[ ${MPI_IDENTITY_REQUIRE_TOOLS:-0} == 1 ]]; then
    fail "away.cmd: no pgrep to check that the producer ended"
else
    ends_producer=""
    echo "SKIP: away.cmd: no pgrep, so the producer's end is not checked (MPI_IDENTITY_REQUIRE_TOOLS=1 makes this a FAIL)"
fi
if [[ $left -eq 1 ]]; then
    pkill -f "$producer" || true
    fail "away.cmd: the refused run left its \`<cmd' input's producer running"
fi
[[ ! -e away.cmd.sam ]] || fail "away.cmd: an output file was left"
# Input agreement precedes opening a stream destination and writing its header,
# not just alignment. A missing peer input must preserve a symlink's target.
printf 'keep input preflight target\n' > input-keep.target
cp input-keep.target input-keep.before
ln -s input-keep.target input-keep.link
for kind in link stdout; do
    out=()
    [[ $kind == link ]] && out=(-o "$PWD/input-keep.link")
    rc=0
    elsewhere "away.preflight.$kind" 1 "$PWD/nofiles" -- -t 2 -K "$KPE" ${out[@]+"${out[@]}"} "$PWD/ref.fa" r1.fq r2.fq || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 && $rc -ne 143 ]] || fail "away.preflight.$kind: exit status $rc, expected input refusal"
    grep -aqF "ERROR: rank 1 cannot read its batches of the input itself: input 1" "away.preflight.$kind.err" \
        || fail "away.preflight.$kind: no missing-input diagnostic" "away.preflight.$kind.err"
    cmp -s input-keep.before input-keep.target || fail "away.preflight.$kind: the stream target was modified"
    [[ -L input-keep.link && ! -s away.preflight.$kind.out ]] || fail "away.preflight.$kind: a link was replaced or a header was written"
done
echo "PASS: a rank that cannot read a plain input itself (missing, smaller, larger, not a regular file; read 1 or 2; rank 1 or 2) stops before output is opened, naming BWA_MEM3_MPI_INPUT=fed$ends_producer"
# The same size, other bases: each batch's bytes are checked against rank 0's
# (a CRC-32), so the rank that reads one stops the run, and no output is left.
rc=0
elsewhere away.samesize 1 "$PWD/samesize" -- -t 2 -K "$KPE" -o "$PWD/away.samesize.sam" "$PWD/ref.fa" r1.fq r2.fq || rc=$?
[[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "away.samesize: exit status $rc, expected a failure" away.samesize.err
grep -aqE "^\[rank 1\] ERROR: read_source: the bytes of file segment [0-9]+ \([0-9]+ bytes at offset [0-9]+\) are not the ones it was made from \(CRC-32 [0-9a-f]{8}, expected [0-9a-f]{8}\)" away.samesize.err \
    || fail "away.samesize: no error from rank 1 that its bytes differ" away.samesize.err
[[ ! -e away.samesize.sam ]] || fail "away.samesize: an output file was left"
if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail "away.samesize: a temporary output file was left"; fi
echo "PASS: a rank whose copy of read 2 has the same size and names but other bases stops the run"
# The same, with rank 0 leaving the temporary file when the launcher ends it,
# as a launcher that ends it with SIGKILL does (MPICH's Hydra): the failing
# rank, which shares the file, removes it itself. Needs a TESTING_BUILD=1
# MPI binary, which honours BWAMEM3_TESTING_MPI_KEEP_TMP_ON_TERM.
if grep -aqF BWAMEM3_TESTING_MPI_KEEP_TMP_ON_TERM "$BWA_MEM3_MPI"; then
    rc=0
    # Every rank gets it (the ranks' environments must match); rank 0 acts on it.
    BWAMEM3_TESTING_MPI_KEEP_TMP_ON_TERM=1 elsewhere away.samesize.kept 1 "$PWD/samesize" -- -t 2 -K "$KPE" \
        -o "$PWD/away.samesize.kept.sam" "$PWD/ref.fa" r1.fq r2.fq || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "away.samesize.kept: exit status $rc, expected a failure" away.samesize.kept.err
    grep -aqE "^\[rank 1\] ERROR: read_source: the bytes of file segment [0-9]+ \([0-9]+ bytes at offset [0-9]+\) are not the ones it was made from" away.samesize.kept.err \
        || fail "away.samesize.kept: no error from rank 1 that its bytes differ" away.samesize.kept.err
    [[ ! -e away.samesize.kept.sam ]] || fail "away.samesize.kept: an output file was left"
    if ls ./*.mpi-tmp.* > /dev/null 2>&1; then
        rm -f ./*.mpi-tmp.*
        fail "away.samesize.kept: the failing rank left the temporary output file when rank 0 did not remove it"
    fi
    echo "PASS: the failing rank removes the temporary output when rank 0 cannot (ended as by SIGKILL)"
else
    echo "SKIP: away.samesize.kept: the MPI binary is not a TESTING_BUILD=1 build (no BWAMEM3_TESTING_MPI_KEEP_TMP_ON_TERM)"
fi
elsewhere away.fed 1 "$PWD/samesize" BWA_MEM3_MPI_INPUT=fed -- -t 2 -K "$KPE" -o "$PWD/away.fed.sam" "$PWD/ref.fa" r1.fq r2.fq \
    || fail "away.fed: exit status $?" away.fed.err
same_as pe.ord.nopg away.fed.sam "away.fed: 2 ranks differ from one process" away.fed.err
summary_check away.fed 2 any
input_check away.fed 2 BWA_MEM3_MPI_INPUT=fed BWA_MEM3_MPI_INPUT=fed
echo "PASS: with BWA_MEM3_MPI_INPUT=fed the same launch writes the single-process output"

# A FIFO on rank 0 is fed ("not a regular file"); input 1 fed with input 2 read
# directly; single-end and sliced batches fed.
mkfifo r1.pipe
cat r1.fq > r1.pipe &
pipe_writer=$!
leg pipe pe "2" any -- -K "$KPE" -o @OUT@ ref.fa r1.pipe r2.fq
wait "$pipe_writer" || fail "pipe: the writer of the FIFO failed"
pipe_writer=""
input_check pipe.np2 2 "not a regular file" direct
leg gzdirect pe "3" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq.gz r2.fq
input_check gzdirect.np3 3 "$NOINDEX" direct
# gzip whose first member's extra field runs past the reader's 18-byte sniff
# with no BC subfield (one XY subfield): the reader starts it on its BGZF path
# and hands it to its gzip decoder at the first member, so rank 0 must find it
# is not BGZF before the other ranks are asked to read it: fed, also to a rank
# that has no copy of it.
for r in r1 r2; do
    gzip -n -c "$r.fq" > "$r.plain.gz"
    {
        printf '\037\213\010\004'
        dd if="$r.plain.gz" bs=1 skip=4 count=6 2> /dev/null
        printf '\024\000XY\020\0000123456789abcdef'
        tail -c +11 "$r.plain.gz"
    } > "$r.xy.gz"
    hdr=$(od -An -t x1 -N 14 "$r.xy.gz" | tr -d ' \n')
    [[ ${hdr:0:8} == 1f8b0804 && ${hdr:20:8} == 14005859 ]] \
        || fail "xy: $r.xy.gz is not gzip with one XY subfield past the 18-byte sniff (header $hdr)"
done
"$BWA_MEM3" mem -t 2 -K "$KPE" ref.fa r1.xy.gz r2.xy.gz > xy.ord.sam 2> xy.ord.err \
    || fail "xy: the single process could not read gzip with an XY subfield" xy.ord.err
same_as pe.ord.nopg xy.ord.sam "xy: one process reads the XY gzip as other reads" xy.ord.err
elsewhere xy.np2 1 "$PWD/nofiles" -- -t 2 -K "$KPE" -o "$PWD/xy.np2.sam" "$PWD/ref.fa" r1.xy.gz r2.xy.gz \
    || fail "xy.np2: exit status $?" xy.np2.err
same_as pe.ord.nopg xy.np2.sam "xy.np2: 2 ranks differ from one process" xy.np2.err
input_check xy.np2 2 "$NOINDEX" "$NOINDEX"
leg sefed se "3" any BWA_MEM3_MPI_INPUT=fed -- -K "$KSE" -o @OUT@ ref.fa r1.fq
input_check sefed.np3 3 BWA_MEM3_MPI_INPUT=fed
echo "PASS: a FIFO is fed, input 1 fed with input 2 read directly, gzip whose extra field has no BC past the sniff fed (also to a rank with no copy), and single-end input fed, each write the single-process output"

leg cmdin se "2" any -- -K "$KSE" -o @OUT@ ref.fa "<gzip -dc r1.fq.gz"

# BGZF: every rank enters its batches at a block. bgzip writes blocks of
# 65280 bytes of text, so most batches start inside a block.
BGZIP=${BGZIP:-bgzip}
if command -v "$BGZIP" > /dev/null; then
    "$BGZIP" -c r1.fq > r1.fq.bgz
    "$BGZIP" -c r2.fq > r2.fq.bgz
    "$BGZIP" -c il.fq > il.fq.bgz
    [[ $(wc -c < r1.fq) -ge $((8 * 65280)) ]] || fail "bgzf: read 1 is too short to span several BGZF blocks"
    leg bgzf pe "2 3" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq.bgz r2.fq.bgz
    for np in 2 3; do input_check "bgzf.np$np" "$np" bgzf bgzf; done
    leg bgzfil il "2" any -- -K "$KPE" -o @OUT@ -p ref.fa il.fq.bgz
    input_check bgzfil.np2 2 bgzf
    leg bgzfgz pe "3" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq.bgz r2.fq.gz
    input_check bgzfgz.np3 3 bgzf "$NOINDEX"
    leg bgzffed pe "3" any BWA_MEM3_MPI_INPUT=fed -- -K "$KPE" -o @OUT@ ref.fa r1.fq.bgz r2.fq.bgz
    input_check bgzffed.np3 3 BWA_MEM3_MPI_INPUT=fed BWA_MEM3_MPI_INPUT=fed
    rc=0
    elsewhere away.bgzf 1 "$PWD/nofiles" -- -t 2 -K "$KPE" -o "$PWD/away.bgzf.sam" "$PWD/ref.fa" r1.fq.bgz r2.fq.bgz || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "away.bgzf: exit status $rc, expected a refusal" away.bgzf.err
    grep -aqE "^ERROR: rank 1 cannot read its batches of the input itself: input 1 \(\`r1\.fq\.bgz'\): .*; set BWA_MEM3_MPI_INPUT=fed to have rank 0 send them$" away.bgzf.err \
        || fail "away.bgzf: no error naming rank 1, input 1 and BWA_MEM3_MPI_INPUT=fed" away.bgzf.err
    [[ ! -e away.bgzf.sam ]] || fail "away.bgzf: an output file was left"
    echo "PASS: BGZF files are read directly by every rank, entered at a block, and a rank that cannot open one stops the run"

    # Stored BGZF gives equal compressed sizes for equal-length text. Each
    # altered block has a valid CRC, but its batch must fail rank 0's checksum.
    # With two ranks and several batches, initial-request fairness gives the
    # peer work before rank 0 can consume the whole input.
    mkdir samebgzf
    "$BGZIP" -l 0 -c r1.fq > r1.crc.bgz
    "$BGZIP" -l 0 -c r2.fq > r2.crc.bgz
    cp r1.crc.bgz samebgzf/r1.crc.bgz
    "$BGZIP" -l 0 -c samesize/r2.fq > samebgzf/r2.crc.bgz
    if [[ $(bytes samebgzf/r2.crc.bgz) -ne $(bytes r2.crc.bgz) ]] || cmp -s samebgzf/r2.crc.bgz r2.crc.bgz; then
        fail "bgzfcrc: the altered BGZF read 2 is not the same size with other content"
    fi
    gzip -cd samebgzf/r2.crc.bgz > samebgzf/decoded.fq
    cmp -s samebgzf/decoded.fq samesize/r2.fq || fail "bgzfcrc: the altered BGZF does not decode to the changed reads"
    leg bgzfcrc pe "2" any -- -K "$KPE" -o @OUT@ ref.fa r1.crc.bgz r2.crc.bgz
    input_check bgzfcrc.np2 2 bgzf bgzf
    printf 'existing output must survive a BGZF checksum failure\n' > away.bgzfcrc.sam
    cp away.bgzfcrc.sam away.bgzfcrc.before
    rc=0
    elsewhere away.bgzfcrc 1 "$PWD/samebgzf" -- -t 2 -K "$KPE" -o "$PWD/away.bgzfcrc.sam" "$PWD/ref.fa" r1.crc.bgz r2.crc.bgz || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 && $rc -ne 143 ]] || fail "away.bgzfcrc: exit status $rc, expected a checksum failure" away.bgzfcrc.err
    grep -aqE '^\[rank 1\] ERROR: read_source: the bytes of BGZF segment [0-9]+ \([0-9]+ bytes, [0-9]+ bytes into the block at offset [0-9]+\) are not the ones it was made from \(CRC-32 [0-9a-f]{8}, expected [0-9a-f]{8}\): the file differs from the one the batch was found in$' away.bgzfcrc.err \
        || fail "away.bgzfcrc: no BGZF batch checksum mismatch from rank 1" away.bgzfcrc.err
    cmp -s away.bgzfcrc.before away.bgzfcrc.sam || fail "away.bgzfcrc: the failed run changed the output file"
    if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail "away.bgzfcrc: a temporary output file was left"; fi
    elsewhere away.bgzfcrcfed 1 "$PWD/samebgzf" BWA_MEM3_MPI_INPUT=fed -- -t 2 -K "$KPE" -o "$PWD/away.bgzfcrcfed.sam" "$PWD/ref.fa" r1.crc.bgz r2.crc.bgz \
        || fail "away.bgzfcrcfed: exit status $?" away.bgzfcrcfed.err
    same_as pe.ord.nopg away.bgzfcrcfed.sam "away.bgzfcrcfed: fed BGZF differs from one process" away.bgzfcrcfed.err
    input_check away.bgzfcrcfed 2 BWA_MEM3_MPI_INPUT=fed BWA_MEM3_MPI_INPUT=fed
    echo "PASS: same-size BGZF with valid block CRCs but different reads fails the batch checksum before replacing output; fed mode matches"

    # BGZF blocks followed by a plain gzip member (cat of a bgzip and a gzip
    # file). The reader reads block by block up to that member and hands the
    # rest of the stream to its gzip decoder; the block walk stops at the same
    # member. Every rank reads directly up to it (reading on past it when a
    # batch starts before it), rank 0 feeds the batches that start from there
    # on, and the output is the single process's. The batch that holds the
    # join is read directly across it, so rank 0 sends less than the text past
    # the join. Rank 0 warns that it feeds the rest once for each input, at any
    # verbosity (here the default and -v 1), and says where the block map ends
    # and why only at -v 4.
    lines=$(wc -l < r1.fq)
    half=$((lines / 2 - (lines / 2) % 4)) # whole records
    tail_text=0
    for r in r1 r2; do
        head -n "$half" "$r.fq" | "$BGZIP" -c > "$r.part.gz"
        tail -n +$((half + 1)) "$r.fq" | gzip -c >> "$r.part.gz"
        tail_text=$((tail_text + $(tail -n +$((half + 1)) "$r.fq" | wc -c)))
    done
    "$BWA_MEM3" mem -t 2 -K "$KPE" ref.fa r1.part.gz r2.part.gz > part.ord.sam 2> part.ord.err \
        || fail "part: the single process cannot read BGZF blocks followed by a gzip member" part.ord.err
    strip_pg part.ord.sam > part.ord.nopg
    cmp -s part.ord.nopg pe.ord.nopg || fail "part: the single process reads the part-BGZF files as other reads"
    leg part part "2 3" any -- -K "$KPE" -o @OUT@ ref.fa r1.part.gz r2.part.gz
    # part_warned <tag>: one warning for each input that rank 0 feeds the rest.
    part_warned() {
        local i warned
        for i in 1 2; do
            warned=$(grep -acE "^\[W::mpi\] input $i \(r$i\.part\.gz\): the ranks read only its first [0-9]+ bytes of text themselves, up to where its BGZF blocks end; rank 0 decompresses and sends the rest" "$1.err" || true)
            [[ $warned -eq 1 ]] || fail "$1: $warned warnings that rank 0 feeds the rest of input $i, not 1" "$1.err"
        done
    }
    for np in 2 3; do
        # Both inputs read directly as BGZF (input_check would also require
        # that no text was sent, which is not so here: see below).
        for i in 1 2; do
            grep -aqxF "[M::mpi] input $i (r$i.part.gz): read directly by every rank (BGZF)" "part.np$np.err" \
                || fail "part.np$np: input $i is not read directly as BGZF" "part.np$np.err"
        done
        part_warned "part.np$np"
        if grep -aq 'block map ends' "part.np$np.err"; then
            fail "part.np$np: rank 0 said where a block map ends below -v 4" "part.np$np.err"
        fi
        sent=$(awk '/^\[M::mpi\] rank 0 sent [0-9]+ bytes of input text/ { print $5 }' "part.np$np.err")
        [[ $sent -gt 0 && $sent -lt $tail_text ]] \
            || fail "part.np$np: rank 0 sent $sent bytes of input text, not some but less than the $tail_text past the join" "part.np$np.err"
    done
    for v in 1 4; do
        mpi 2 "part.v$v" -- -v "$v" -t 2 -K "$KPE" -o "part.v$v.sam" ref.fa r1.part.gz r2.part.gz \
            || fail "part.v$v: exit status $?" "part.v$v.err"
        same_as part.ord.nopg "part.v$v.sam" "part.v$v: 2 ranks at -v $v differ from one process" "part.v$v.err"
        part_warned "part.v$v"
    done
    for i in 1 2; do
        grep -aqE "^\[M::mpi\] input $i \(r$i\.part\.gz\): its BGZF block map ends at byte [0-9]+ of the file \(a gzip member that is not a BGZF block\), [0-9]+ bytes into its text; rank 0 feeds the batches that start from there on, and the reader reads on through its gzip decoder" part.v4.err \
            || fail "part.v4: rank 0 did not say where the BGZF blocks of input $i end" part.v4.err
    done
    if grep -aq 'block map ends' part.v1.err; then fail "part.v1: rank 0 said where a block map ends at -v 1" part.v1.err; fi
    echo "PASS: part: BGZF blocks followed by gzip are read directly up to there, across it within a batch, and fed after, with one warning per input at any verbosity"

    # Two bgzip outputs joined, with a reserved header flag set on the first
    # block of the second. That member is not a BGZF block, and the gzip
    # decoder the reader hands it to rejects the flag, so the single process
    # stops with the reader's error; the run must stop with the same error
    # and leave no output.
    for r in r1 r2; do
        head -n "$half" "$r.fq" | "$BGZIP" -c > "$r.flag.bgz"
        tail -n +$((half + 1)) "$r.fq" | "$BGZIP" -c > "$r.flag.tail"
        flg=$(od -An -t x1 -j 3 -N 1 "$r.flag.tail" | tr -d ' ')
        [[ $flg == 04 ]] || fail "flag: bgzip's first header has FLG $flg, not 04"
        printf '\044' | dd of="$r.flag.tail" bs=1 seek=3 conv=notrunc 2> /dev/null
        cat "$r.flag.tail" >> "$r.flag.bgz"
    done
    rc=0
    "$BWA_MEM3" mem -t 2 -K "$KPE" ref.fa r1.flag.bgz r2.flag.bgz > flag.ord.sam 2> flag.ord.err || rc=$?
    [[ $rc -ne 0 ]] || fail "flag: the single process read a gzip member with a reserved header flag" flag.ord.err
    want=$(grep -a '^\[bseq_read_fast\]' flag.ord.err | head -n 1)
    [[ -n $want ]] || fail "flag: the single process failed without the reader's error" flag.ord.err
    rc=0
    mpi 3 flag.np3 -- -t 2 -K "$KPE" -o flag.np3.sam ref.fa r1.flag.bgz r2.flag.bgz || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "flag: exit status $rc, but the single process failed" flag.np3.err
    grep -aqxF "$want" flag.np3.err || fail "flag: 3 ranks did not stop with the reader's error '$want'" flag.np3.err
    [[ ! -e flag.np3.sam ]] || fail "flag: an output file was left"
    echo "PASS: flag: a member the gzip decoder rejects after BGZF blocks stops 3 ranks with the reader's error, as it stops one process"
elif [[ ${MPI_IDENTITY_REQUIRE_TOOLS:-0} == 1 ]]; then
    fail "bgzf: no '$BGZIP' to write BGZF input (set BGZIP)"
else
    echo "SKIP: bgzf: no '$BGZIP' to write BGZF input (set BGZIP; MPI_IDENTITY_REQUIRE_TOOLS=1 makes this a FAIL)"
fi

# Ordinary gzip checkpoints: exercise the real command dispatch of both
# executables without an MPI launcher. Index creation is always explicit.
"$BWA_MEM3" gzip-index -s 65536 r1.fq.gz > gzi.cli.out 2> gzi.cli.err || fail "gzip-index: default executable" gzi.cli.err
"$BWA_MEM3_MPI" gzip-index -s 65536 r2.fq.gz > gzi.mpicli.out 2> gzi.mpicli.err || fail "gzip-index: MPI executable" gzi.mpicli.err
[[ ! -s gzi.cli.out && ! -s gzi.mpicli.out ]] || fail "gzip-index wrote to stdout"
if grep -aq 'M::mpi\]' gzi.mpicli.err; then fail "gzip-index entered the MPI mem driver" gzi.mpicli.err; fi
leg indexed pe "1 2 3 4" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq.gz r2.fq.gz
for np in 1 2 3 4; do input_check "indexed.np$np" "$np" indexed indexed; done
leg indexedfed pe "3" any BWA_MEM3_MPI_INPUT=fed -- -K "$KPE" -o @OUT@ ref.fa r1.fq.gz r2.fq.gz
input_check indexedfed.np3 3 BWA_MEM3_MPI_INPUT=fed BWA_MEM3_MPI_INPUT=fed
leg indexedplain pe "2" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq.gz r2.fq
input_check indexedplain.np2 2 indexed direct
# One compressed input can be indexed while the other remains fed.
cp r2.fq.gz r2.noindex.gz
leg indexedmixed pe "3" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq.gz r2.noindex.gz
input_check indexedmixed.np3 3 indexed "$NOINDEX"
leg plainindexed pe "2" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq.gz
input_check plainindexed.np2 2 direct indexed
if [[ -f r2.fq.bgz ]]; then
    leg indexedbgzf pe "2" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq.gz r2.fq.bgz
    input_check indexedbgzf.np2 2 indexed bgzf
else
    echo "SKIP: indexedbgzf: no BGZF fixture (needs '$BGZIP')"
fi
leg indexedse se "2" any -- -K "$KSE" -o @OUT@ ref.fa r1.fq.gz
input_check indexedse.np2 2 indexed
# A default sidecar name too long for the file system (the input's own name
# fits) cannot exist: the input is fed, as one with no index is.
name_max=$(getconf NAME_MAX .)
long_stem=$(printf 'g%.0s' $(seq 1 $((name_max - 3 - 5))))
cp r1.fq.gz "$long_stem.fq.gz"
leg longgz se "2" any -- -K "$KSE" -o @OUT@ ref.fa "$long_stem.fq.gz"
input_check longgz.np2 2 "$NOINDEX"
rm -f "$long_stem.fq.gz"

# A custom CLI output has a real per-input consumer. No default sidecar is
# present for this input; selectors are read on rank 0 alone.
cp r1.fq.gz r1.custom.gz
"$BWA_MEM3" gzip-index -s 65536 -o custom.gzi r1.custom.gz > custom.cli.out 2> custom.cli.err || fail "gzip-index: custom output" custom.cli.err
leg customindex pe "2" any BWA_MEM3_MPI_GZIP_INDEX1="$PWD/custom.gzi" -- -K "$KPE" -o @OUT@ ref.fa r1.custom.gz r2.fq.gz
input_check customindex.np2 2 indexed indexed
leg customindex2 pe "2" any BWA_MEM3_MPI_GZIP_INDEX2="$PWD/r2.fq.gz.bwa-mem3.gzi" -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq.gz
input_check customindex2.np2 2 direct indexed

# An ordinary gzip file whose first member has a long extra field with no BC
# subfield (an 'RA' subfield, as dictzip writes): its first 18 bytes leave
# BGZF open, so the reader starts on its BGZF path and its first read hands the
# file to the gzip decoder. Rank 0 must decide from the whole header, as that
# read does: the file is ordinary gzip, read through its checkpoint index (no
# input text sent), and an explicit index for it is accepted.
gzip -nc < r1.fq > ra.tmp.gz
flg=$(od -An -t x1 -j 3 -N 1 ra.tmp.gz | tr -d ' ')
[[ $flg == 00 ]] || fail "ra: gzip's header has FLG $flg, not 00"
{
    dd if=ra.tmp.gz bs=1 count=3 2> /dev/null
    printf '\004'
    dd if=ra.tmp.gz bs=1 skip=4 count=6 2> /dev/null
    printf '\024\000RA\020\000' # XLEN 20: subfield RA of 16 bytes
    printf '0123456789abcdef'
    tail -c +11 ra.tmp.gz
} > r1.ra.gz
rm -f ra.tmp.gz
oracle ra -K "$KPE" ref.fa r1.ra.gz r2.fq.gz
cmp -s ra.ord.nopg pe.ord.nopg || fail "ra: the single process reads the long-extra-field gzip as other reads"
"$BWA_MEM3" gzip-index -s 65536 r1.ra.gz > ra.cli.out 2> ra.cli.err || fail "gzip-index: long extra field" ra.cli.err
leg raindexed pe "2" any -- -K "$KPE" -o @OUT@ ref.fa r1.ra.gz r2.fq.gz
input_check raindexed.np2 2 indexed indexed
cp r1.ra.gz r1.ra2.gz
"$BWA_MEM3" gzip-index -s 65536 -o ra.gzi r1.ra2.gz > ra2.cli.out 2> ra2.cli.err || fail "gzip-index: long extra field, custom output" ra2.cli.err
leg raoverride pe "2" any BWA_MEM3_MPI_GZIP_INDEX1="$PWD/ra.gzi" -- -K "$KPE" -o @OUT@ ref.fa r1.ra2.gz r2.fq.gz
input_check raoverride.np2 2 indexed indexed
echo "PASS: ra: a gzip whose first member has a long extra field with no BC subfield is read through its index, also an explicit one"

# Startup refusals must not replace an existing output or merely time out.
# index_refusal <tag> <diagnostic regexp> <env...> -- <input paths...>
index_refusal() {
    local tag=$1 want=$2 rc=0
    shift 2
    local envs=()
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    printf 'existing output must survive an indexed-gzip startup failure\n' > "$tag.sam"
    cp "$tag.sam" "$tag.before"
    mpi 2 "$tag" ${envs[@]+"${envs[@]}"} -- -t 2 -K "$KPE" -o "$tag.sam" ref.fa "$@" || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 && $rc -ne 143 ]] || fail "$tag: exit status $rc, expected a refusal" "$tag.err"
    grep -aqE "$want" "$tag.err" || fail "$tag: no expected index diagnostic" "$tag.err"
    if grep -aq 'M::mem_process_seqs\] Processed' "$tag.err"; then fail "$tag: aligned before refusing index" "$tag.err"; fi
    cmp -s "$tag.before" "$tag.sam" || fail "$tag: changed existing output"
    if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail "$tag: a temporary output file was left"; fi
}
index_refusal gzi.missing 'BWA_MEM3_MPI_GZIP_INDEX1.*BWA_MEM3_MPI_INPUT=fed' BWA_MEM3_MPI_GZIP_INDEX1="$PWD/no-index-here" -- r1.fq.gz r2.fq.gz
index_refusal gzi.empty 'BWA_MEM3_MPI_GZIP_INDEX1.*empty' BWA_MEM3_MPI_GZIP_INDEX1= -- r1.fq.gz r2.fq.gz
index_refusal gzi.plain 'BWA_MEM3_MPI_GZIP_INDEX1.*ordinary gzip' BWA_MEM3_MPI_GZIP_INDEX1="$PWD/custom.gzi" -- r1.fq r2.fq
index_refusal gzi.fifo 'BWA_MEM3_MPI_GZIP_INDEX1.*ordinary gzip' BWA_MEM3_MPI_GZIP_INDEX1="$PWD/custom.gzi" -- r1.pipe r2.fq
index_refusal gzi.stdin 'BWA_MEM3_MPI_GZIP_INDEX1.*ordinary gzip' BWA_MEM3_MPI_GZIP_INDEX1="$PWD/custom.gzi" -- -
index_refusal gzi.noinput2 'BWA_MEM3_MPI_GZIP_INDEX2.*no second input' BWA_MEM3_MPI_GZIP_INDEX2="$PWD/custom.gzi" -- r1.fq.gz
# A refusal while rank 0 opens its inputs ends a `<cmd` read 1's producer it
# already started (a duration made of this script's pid, so pgrep finds no
# other process): the index of read 2 is missing.
gzi_producer="sleep 8$$"
index_refusal gzi.cmd 'BWA_MEM3_MPI_GZIP_INDEX2.*BWA_MEM3_MPI_INPUT=fed' BWA_MEM3_MPI_GZIP_INDEX2="$PWD/no-index-here" \
    -- "<sh -c 'cat r1.fq; exec $gzi_producer'" r2.fq.gz
if command -v pgrep > /dev/null; then
    left=0
    for _ in 1 2 3 4 5 6 7 8 9 10; do
        prc=0
        pgrep -f "$gzi_producer" > /dev/null || prc=$?
        if [[ $prc -eq 0 ]]; then
            left=1
            break
        fi
        [[ $prc -eq 1 ]] || fail "gzi.cmd: pgrep could not list processes (status $prc)"
        sleep 0.2
    done
    if [[ $left -eq 1 ]]; then
        pkill -f "$gzi_producer" || true
        fail "gzi.cmd: the refused run left its \`<cmd' input's producer running"
    fi
elif [[ ${MPI_IDENTITY_REQUIRE_TOOLS:-0} == 1 ]]; then
    fail "gzi.cmd: no pgrep to check that the producer ended"
else
    echo "SKIP: gzi.cmd: no pgrep, so the producer's end is not checked (MPI_IDENTITY_REQUIRE_TOOLS=1 makes this a FAIL)"
fi
if [[ -f r1.fq.bgz ]]; then
    index_refusal gzi.bgzf 'BWA_MEM3_MPI_GZIP_INDEX1.*ordinary gzip' BWA_MEM3_MPI_GZIP_INDEX1="$PWD/custom.gzi" -- r1.fq.bgz r2.fq
else
    echo "SKIP: gzi.bgzf: no BGZF fixture (needs '$BGZIP')"
fi
cp r1.fq.gz.bwa-mem3.gzi gzi.good
printf 'broken sidecar\n' > r1.fq.gz.bwa-mem3.gzi
index_refusal gzi.corrupt 'gzip index.*BWA_MEM3_MPI_INPUT=fed' -- r1.fq.gz r2.fq.gz
index_refusal gzi.explicitcorrupt 'gzip index.*BWA_MEM3_MPI_INPUT=fed' BWA_MEM3_MPI_GZIP_INDEX1="$PWD/r1.fq.gz.bwa-mem3.gzi" -- r1.fq.gz r2.fq.gz
# Forced fed bypasses corrupt default and invalid explicit selectors entirely.
leg indexbypass pe "2" any BWA_MEM3_MPI_INPUT=fed BWA_MEM3_MPI_GZIP_INDEX1="$PWD/no-index-here" BWA_MEM3_MPI_GZIP_INDEX2= -- -K "$KPE" -o @OUT@ ref.fa r1.fq.gz r2.fq.gz
input_check indexbypass.np2 2 BWA_MEM3_MPI_INPUT=fed BWA_MEM3_MPI_INPUT=fed
leg indexbypassse se "2" any BWA_MEM3_MPI_INPUT=fed BWA_MEM3_MPI_GZIP_INDEX2="$PWD/no-index-here" -- -K "$KSE" -o @OUT@ ref.fa r1.fq.gz
input_check indexbypassse.np2 2 BWA_MEM3_MPI_INPUT=fed
mv gzi.good r1.fq.gz.bwa-mem3.gzi
cp r1.fq.gz.bwa-mem3.gzi gzi.unreadable
chmod 000 gzi.unreadable
if [[ ! -r gzi.unreadable ]]; then
    index_refusal gzi.unreadable-refusal 'gzip index.*BWA_MEM3_MPI_INPUT=fed' BWA_MEM3_MPI_GZIP_INDEX1="$PWD/gzi.unreadable" -- r1.fq.gz r2.fq.gz
else
    echo "SKIP: index permissions do not prevent this user reading a mode-000 file"
fi
chmod 600 gzi.unreadable
# Non-regular sidecars must fail without waiting for a FIFO writer.
mkfifo gzi.fifo-index
index_refusal gzi.fifo-index-refusal 'gzip index.*BWA_MEM3_MPI_INPUT=fed' BWA_MEM3_MPI_GZIP_INDEX1="$PWD/gzi.fifo-index" -- r1.fq.gz r2.fq.gz
# A dangling default is present but unusable, not an absent optional index.
cp r1.fq.gz r1.dangling.gz
ln -s no-index-here r1.dangling.gz.bwa-mem3.gzi
index_refusal gzi.dangling 'gzip index.*BWA_MEM3_MPI_INPUT=fed' -- r1.dangling.gz r2.fq.gz
rc=0
elsewhere away.gzi 1 "$PWD/nofiles" -- -t 2 -K "$KPE" -o "$PWD/away.gzi.sam" "$PWD/ref.fa" r1.fq.gz r2.fq.gz || rc=$?
[[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 && $rc -ne 143 ]] || fail "away.gzi: exit status $rc, expected a refusal" away.gzi.err
grep -aq 'rank 1 cannot read its batches.*BWA_MEM3_MPI_INPUT=fed' away.gzi.err || fail "away.gzi: no source accessibility refusal" away.gzi.err
[[ ! -e away.gzi.sam ]] || fail "away.gzi: an output file was left"
if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail "away.gzi: a temporary output file was left"; fi

# Peers receive checkpoints, not paths to sidecars: this directory has none.
mkdir gzip-noindex
cp r1.fq.gz r2.fq.gz gzip-noindex/
elsewhere gzi.rootonly 1 "$PWD/gzip-noindex" BWA_MEM3_MPI_GZIP_INDEX1="$PWD/custom.gzi" -- -t 2 -K "$KPE" -o "$PWD/gzi.rootonly.sam" "$PWD/ref.fa" r1.fq.gz r2.fq.gz || fail "gzi.rootonly: peer needed a sidecar" gzi.rootonly.err
same_as pe.ord.nopg gzi.rootonly.sam "gzi.rootonly: changed output" gzi.rootonly.err
input_check gzi.rootonly 2 indexed indexed

if [[ -f r2.crc.bgz ]]; then
    # Strip only the first BGZF header's BC extra field: the first member is
    # now ordinary gzip, later BGZF members remain legal concatenated gzip.
    # Stored deflate keeps equal-length changed reads at equal compressed size.
    mkdir samegzip
    for dir in . samebgzf; do
        stored_dir=.
        [[ $dir == . ]] || stored_dir=samegzip
        {
            printf '\037\213\010\000\000\000\000\000\000\377'
            tail -c +19 "$dir/r2.crc.bgz"
        } > "$stored_dir/r2.stored.gz"
    done
    cp r1.fq.gz samegzip/r1.fq.gz
    gzip -cd samegzip/r2.stored.gz > samegzip/decoded.fq
    cmp -s samegzip/decoded.fq samesize/r2.fq || fail "gzicrc: altered gzip does not decode to changed reads"
    [[ $(bytes r2.stored.gz) -eq $(bytes samegzip/r2.stored.gz) ]] || fail "gzicrc: compressed sizes differ"
    "$BWA_MEM3" gzip-index -s 65536 r2.stored.gz > stored.cli.out 2> stored.cli.err || fail "gzip-index: stored member fixture" stored.cli.err
    leg gzicrc pe "2" any -- -K "$KPE" -o @OUT@ ref.fa r1.fq.gz r2.stored.gz
    input_check gzicrc.np2 2 indexed indexed
    printf 'existing output must survive a gzip batch checksum failure\n' > away.gzicrc.sam
    cp away.gzicrc.sam away.gzicrc.before
    rc=0
    elsewhere away.gzicrc 1 "$PWD/samegzip" -- -t 2 -K "$KPE" -o "$PWD/away.gzicrc.sam" "$PWD/ref.fa" r1.fq.gz r2.stored.gz || rc=$?
    [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 && $rc -ne 143 ]] || fail "away.gzicrc: exit status $rc, expected a checksum failure" away.gzicrc.err
    grep -aqE '^\[rank 1\] ERROR: read_source: the bytes of gzip segment .* are not the ones it was made from \(CRC-32 [0-9a-f]{8}, expected [0-9a-f]{8}\)' away.gzicrc.err || fail "away.gzicrc: no decompressed batch CRC refusal" away.gzicrc.err
    cmp -s away.gzicrc.before away.gzicrc.sam || fail "away.gzicrc: changed existing output"
    if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail "away.gzicrc: a temporary output file was left"; fi
    elsewhere away.gzicrcfed 1 "$PWD/samegzip" BWA_MEM3_MPI_INPUT=fed -- -t 2 -K "$KPE" -o "$PWD/away.gzicrcfed.sam" "$PWD/ref.fa" r1.fq.gz r2.stored.gz || fail "away.gzicrcfed: fed launch failed" away.gzicrcfed.err
    same_as pe.ord.nopg away.gzicrcfed.sam "away.gzicrcfed: changed output" away.gzicrcfed.err
    # Root must reject a stale sidecar even when the new source size is equal.
    cp r2.stored.gz stored.good
    cp samegzip/r2.stored.gz r2.stored.gz
    index_refusal gzi.stale 'gzip index.*BWA_MEM3_MPI_INPUT=fed' -- r1.fq.gz r2.stored.gz
    mv stored.good r2.stored.gz
    echo "PASS: indexed gzip same-size changed source and decompressed batch CRC refusals preserve existing output"
else
    echo "SKIP: indexed gzip same-size changed-source and batch-CRC fixtures require bgzip"
fi
echo "PASS: indexed gzip selection, mixed modes, zero fed text, root-only indices, a too-long default name and index refusals"

# Standard input reaches rank 0 only through the launcher, which not every
# launcher build forwards (Open MPI 5 on macOS delivers no end of input).
if printf 'x\n' | with_timeout 20 "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} -np 1 wc -c 2> stdin.probe.err \
    | grep -qx ' *2'; then
    # An input smaller than one pipe buffer, which every forwarding launcher
    # delivers, so the stdin path on rank 0 is tested on each of them. Its two
    # batches reach two ranks with a window of one (as in the short-input loop).
    MPI_STDIN=short.4.fq leg stdin-small short.4 "3" any BWA_MEM3_MPI_WINDOW=1 -- -K 1 -o @OUT@ ref.fa -
    input_check stdin-small.np3 3 "not a file"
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
        input_check stdin.np3 3 "not a file"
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
# Force cleanup's stat/unlink interleaving without adding a production hook.
"${CXX:-c++}" -std=c++11 "$HERE/../mpi_tmp_cleanup_race_test.cpp" -o "$OUT_DIR/tmp-race-probe"
"$OUT_DIR/tmp-race-probe" "$OUT_DIR"
# Plant collisions at the actual nonce-bearing name, before its broadcast.
# MPI's profiling interface keeps this injection out of the production binary.
probe_lib="$OUT_DIR/mpi-output-probe.so"
probe_flags=(-shared -fPIC)
# LD_PRELOAD splits on whitespace (a TMPDIR may hold a space); the search path
# keeps it.
probe_env=("LD_PRELOAD=mpi-output-probe.so" "LD_LIBRARY_PATH=$OUT_DIR${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}")
if [[ $(uname -s) == Darwin ]]; then
    probe_flags=(-dynamiclib)
    probe_env=("DYLD_INSERT_LIBRARIES=$probe_lib")
fi
"${MPICC:-mpicc}" "${probe_flags[@]}" "$HERE/mpi_output_probe.c" -o "$probe_lib"
for shape in normal compact; do
    destination=collision.sam
    prefix=$destination
    if [[ $shape == compact ]]; then
        destination=$longname
        prefix=./bwa-mem3
    fi
    for kind in file link; do
        echo 'keep output' > "$destination"
        echo 'keep collision' > collision.target
        rc=0
        with_timeout "$TIMEOUT_S" "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} \
            -np 1 env "${probe_env[@]}" MPI_TEST_TMP_PREFIX="$prefix" MPI_TEST_TMP_DIR=. \
            MPI_TEST_TMP_KIND="$kind" MPI_TEST_TMP_TARGET=collision.target \
            "$BWA_MEM3_MPI" mem -t 2 -K "$KPE" -o "$destination" ref.fa r1.fq r2.fq : \
            -np 1 "$BWA_MEM3_MPI" mem -t 2 -K "$KPE" -o "$destination" ref.fa r1.fq r2.fq \
            < /dev/null > collision.out 2> collision.err || rc=$?
        [[ $rc -ne 0 && $rc -ne 124 && $rc -ne 137 ]] || fail "collision $shape $kind: exit status $rc, expected a creation refusal" collision.err
        cname=$(cat probe.candidate)
        grep -aqF '[E::mpi] cannot create ' collision.err || fail "collision $shape $kind: no temporary-file creation error" collision.err
        [[ $(cat "$destination") == 'keep output' && $(cat collision.target) == 'keep collision' ]] \
            || fail "collision $shape $kind: the destination or link target was changed"
        [[ $(cat "$cname") == 'keep collision' ]] || fail "collision $shape $kind: the preexisting temporary name was changed or removed"
        if [[ $kind == link ]]; then [[ -L $cname ]] || fail 'collision: the preexisting link was replaced'; fi
        [[ ! -s collision.out ]] || fail "collision $shape $kind: a refused run wrote output"
        rm "$cname" probe.candidate
    done
done
if ls ./*.mpi-tmp.* > /dev/null 2>&1; then fail 'longname: a temporary output file was left'; fi
echo 'PASS: long names use atomic rename; normal and compact nonce-name collisions preserve files and links'
# Messages larger than one 16 MiB piece (input forced fed, so it passes
# through rank 0): two batches, each over 16 MiB of
# input (long read names) and of SAM text, so rank 1's batch goes to it and
# its text back through rank 0 (standard output) in several pieces.
pad=$(printf '%080d' 0)
awk -v pad="$pad" '{ l[NR] = $0 }
    END { for (c = 0; c < 16; c++) for (i = 1; i <= NR; i++) {
              if (i % 4 == 1) { n = substr(l[i], 2); sub(/\/1$/, "", n); print "@c" c "_" n "_" pad }
              else print l[i] } }' r1.fq > huge.fq
oracle huge -K 6400000 ref.fa huge.fq
leg huge huge "2" zero BWA_MEM3_MPI_INPUT=fed -- -K 6400000 ref.fa huge.fq
input_check huge.np2 2 BWA_MEM3_MPI_INPUT=fed
# Rank 0 sends input text only to rank 1, which aligned exactly one batch, so
# the bytes sent are that one batch's input: one transfer over DATA_PIECE.
sent=$(awk '/^\[M::mpi\] rank 0 sent [0-9]+ bytes of input text/ { print $5 }' huge.np2.err)
r1_batches=$(awk '/^\[M::mpi\] rank 1 of 2 aligned [0-9]+ batches;/ { print $7 }' huge.np2.err)
[[ $r1_batches == 1 ]] || fail "huge: rank 1 aligned ${r1_batches:-no} batches, not exactly one" huge.np2.err
[[ -n $sent && $sent -gt 16777216 ]] || fail "huge: rank 1's single fed batch did not exceed DATA_PIECE (${sent:-missing} bytes)" huge.np2.err
grep -aqE '^\[M::mpi\] rank 0 scanned [0-9]+ reads in 2 batches' huge.np2.err || fail "huge: not two batches" huge.np2.err
[[ $(awk '{ s += length($0) + 1 } END { print s }' huge.fq) -gt $((2 * 16777216)) ]] || fail "huge: the input is not two 16 MiB batches"
via=$(awk '/^\[M::mpi\] rank 1 of 2 aligned 1 batches;/ { print $14 }' huge.np2.err)
if grep -aq 'largest fragment' huge.np2.err; then fail 'huge: the largest-fragment line is printed below -v 4' huge.np2.err; fi
[[ -n $via && $via -gt 16777216 ]] || fail "huge: rank 1 did not send over 16 MiB of text through rank 0 (${via:-no batch})" huge.np2.err
# Both batches plus the header fit one 64 MiB block: whichever batch rank 1
# owns is one individual fragment over DATA_PIECE, not two smaller fragments.
# -v 4 adds rank 0's per-rank largest-fragment line.
leg hugeblock huge "2" zero BWA_MEM3_MPI_INPUT=fed BWA_MEM3_MPI_OUT_BLOCK=67108864 -- -v 4 -K 6400000 -o @OUT@ ref.fa huge.fq
input_check hugeblock.np2 2 BWA_MEM3_MPI_INPUT=fed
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
leg badblock pe "2" zero BWA_MEM3_MPI_OUT_BLOCK=1000 BWA_MEM3_MPI_INPUT=bogus -- -K "$KPE" -o @OUT@ ref.fa r1.fq r2.fq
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
grep -aqF "[W::mpi] BWA_MEM3_MPI_OUT_BLOCK=1000 is not a power of two" badblock.np2.err \
    || fail "badblock: no warning for a malformed BWA_MEM3_MPI_OUT_BLOCK" badblock.np2.err
grep -aqF "[W::mpi] BWA_MEM3_MPI_INPUT=bogus is not auto or fed; using the default" badblock.np2.err \
    || fail "badblock: no warning for a malformed BWA_MEM3_MPI_INPUT" badblock.np2.err
input_check badblock.np2 2 direct direct
echo "PASS: a malformed BWA_MEM3_MPI_OUT_BLOCK or BWA_MEM3_MPI_INPUT is reported and the default used"

# --- 6. sliced batches ------------------------------------------------------------------
oracle sliced -K "$KPE" --cohort-slices 3 ref.fa r1.fq r2.fq
leg sliced sliced "2" any BWA_MEM3_COHORT_SLICE_ALL=1 -- -K "$KPE" --cohort-slices 3 -o @OUT@ ref.fa r1.fq r2.fq
grep -aq '(cohort slice)$' sliced.np2.err || fail "sliced: rank 0 read no batch in slices" sliced.np2.err
leg slicedfed sliced "2" any BWA_MEM3_COHORT_SLICE_ALL=1 BWA_MEM3_MPI_INPUT=fed -- -K "$KPE" --cohort-slices 3 -o @OUT@ ref.fa r1.fq r2.fq
input_check slicedfed.np2 2 BWA_MEM3_MPI_INPUT=fed BWA_MEM3_MPI_INPUT=fed
grep -aq '(cohort slice)$' slicedfed.np2.err || fail "slicedfed: rank 0 read no batch in slices" slicedfed.np2.err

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
# BAM is BGZF, which every rank would otherwise read directly.
"$BWA_MEM3" mem -t 2 --bam -o in.bam ref.fa r1.fq r2.fq 2> in.bam.err || fail "writing a BAM" in.bam.err
bad_input inbam "input \`in.bam' is BAM, not FASTQ or FASTA. Convert it with samtools" in.bam
bad_input uneven2 "the 2nd file has fewer sequences: it holds 7999" r1.fq short2.fq
bad_input uneven1 "the 1st file has fewer sequences: it holds 7999" short2.fq r1.fq
echo "PASS: SAM or BAM input and files with different numbers of reads stop a 2-rank run as they stop a single process"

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
# planted <tag> <np> <path> <prefix> <kind>: the profiling shim plants a
# <kind> at rank 0's chosen nonce name in blind.dir before broadcasting it.
# With 3 ranks, rank 1 shares rank 0's directory. The last rank must reject
# the planted object, fall back safely, and leave it untouched.
planted() {
    local tag=$1 np=$2 path=$3 prefix=$4 kind=$5 last=$(($2 - 1)) reason candidate
    local run=("$BWA_MEM3_MPI" mem -t 2 -K "$KPE" -o "$path" ref.fa r1.fq r2.fq) same=()
    [[ $np -eq 3 ]] && same=(: -np 1 env BWA_MEM3_MPI_OUT_BLOCK=65536 "${run[@]}")
    rc=0
    with_timeout "$TIMEOUT_S" "$MPIRUN" ${MPIRUN_ARGS[@]+"${MPIRUN_ARGS[@]}"} \
        -np 1 env BWA_MEM3_MPI_OUT_BLOCK=65536 "${probe_env[@]}" MPI_TEST_TMP_PREFIX="$prefix" \
        MPI_TEST_TMP_DIR=blind.dir MPI_TEST_TMP_KIND="$kind" MPI_TEST_TMP_TARGET=/dev/null \
        MPI_TEST_TMP_TEMPLATE=identity.template "${run[@]}" \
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
    candidate=$(cat probe.candidate)
    case $kind in
        file) cmp -s identity.template "$candidate" || fail "$tag: unrelated file was modified" ;;
        fifo) [[ -p $candidate ]] || fail "$tag: unrelated FIFO was replaced" ;;
        link) [[ -L $candidate && $(readlink "$candidate") == /dev/null ]] || fail "$tag: unrelated link was replaced" ;;
    esac
    rm "$candidate" probe.candidate
    no_tmp "$tag"
    no_tmp "$tag" blind.dir
}
for shape in normal compact; do
    path=identity.sam
    prefix=$path
    if [[ $shape == compact ]]; then
        path=$longname
        prefix=./bwa-mem3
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
