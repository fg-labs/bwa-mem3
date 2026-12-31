#!/usr/bin/env bash
# test/regression/dist_subset_identity.sh
#
# A run split over several processes must write exactly what one process
# writes. This checks the seam in main_mem (src/mem_dist.h), the rank-side
# engine (src/cohort_engine.h) and the offset writer (src/offset_writer.h)
# without MPI, through the test-only driver of a TESTING_BUILD=1 binary
# (src/mem_dist_local.cpp): BWAMEM3_TESTING_DIST=<r>/<R> makes one process play
# rank r of R, aligning the batches whose index is r modulo R.
#
# For each input shape (paired two-file, -p interleaved, -p with reads that
# have no mate (also under --compat=bwa-mem), single-end, FASTA
# single-end, and paired and single-end with every batch read in slices,
# BWA_MEM3_COHORT_SLICE_ALL=1) and each R in a spread of 1 to 4:
#   1. pass 1: each of the R processes writes its batches' text and lengths;
#      each text's size must be the sum of its lengths, and the header (rank
#      0's) and the batches merged by index must equal the ordinary run's
#      output;
#   2. pass 2: the R processes, started at once, write their batches into one
#      -o file at the offsets the lengths give (whole aligned blocks, then the
#      partial ones); the file must equal the ordinary run's output, and,
#      @PG included, the merged pass 1 byte for byte. With an even R the file
#      starts with stale bytes past the output's end, so rank 0 must set its
#      final length;
#   3. non-vacuity: each process says (-v 4) that it ran through the driver
#      and how many batches it aligned; with R >= 2 at least two aligned one or
#      more, and the input has more batches than R. The fixture's equal-score
#      ties are broken by a hash of the global read index
#      (test/framework/tie_fixture.sh), so a rank that numbered its reads from
#      anything but its batches' place in the whole input would differ.
# The ordinary run is the oracle; @PG is left out of every comparison (its CL
# holds the -o path). Pass 2 uses 4 KiB blocks, so batches have bodies, except
# one leg with 1 MiB blocks, where no batch holds a whole block. A sliced
# batch spans several items: for paired input partial slices and the item that
# completes the batch, for single-end input one whole item per slice. One
# paired leg ends a sliced batch with the read-less item that flushes it, on
# the rank that holds the last batch. Some legs serve input as file ranges, the others as
# memory copies (BWAMEM3_TESTING_DIST_INPUT). One leg holds each request for
# a batch until every batch given before it has been handed on, as a
# coordinator may (BWAMEM3_TESTING_DIST_HOLD); the driver hands on each rank's
# first batch only once the read step has asked for the next one, so that
# request waits whatever the threads' timing, and the leg checks that it did:
# the pipeline must align and write the earlier batches meanwhile.
#
#   4. Modes: --bam, --meth, --legacy-reader, --fastq-list, and --fast (or
#      --extend-mate-concordant with a chain cap) on two files without a fixed
#      insert size are refused on two processes with an ERROR: line from rank 0
#      that says to run as a single process (rank 1 exits 1 too), before the
#      driver opens a file; --legacy-reader on one runs unsplit and writes the
#      ordinary output. On reads whose records depend on the chain cap's mate
#      window (checked), two processes equal the ordinary run for --fast with
#      -I, --insert-size-file, -p, one file, no chain cap or a fixed window,
#      and for --extend-mate-concordant without a cap, as does --fast alone on
#      one process. -p with a second file is warned about by rank 0 only.
#      SAM input and files with different numbers of reads are refused with
#      the ordinary run's message.
#   0. Driver errors (checked first): a malformed BWAMEM3_TESTING_DIST,
#      _DIST_BLOCK or _DIST_HOLD (a sign included), a split run without -o, and
#      a split run with the READ_ID_BASE or ITEM_LOG test hook or a malformed
#      WRITE_DELAY_MS each exit 1 with an ERROR: line naming the cause, before
#      the driver opens anything; a rank other than 0 that cannot open an
#      input says so, and compressed input, a FIFO input (without waiting for
#      a writer) or an unknown _DIST_INPUT is refused, as is an output file of
#      the driver's own that is one of the read inputs (the input is left as
#      it was). After the paired legs, a lengths table that lists a batch or
#      the header twice, misses a batch, has another header length or whose
#      lengths sum past the largest file offset is refused, and on rank 0 a
#      table missing an interior batch leaves the existing output as it was.
#      --legacy-reader on one process without -o writes the ordinary output
#      to standard output.
#
# Any early exit fails: the script prints a FAIL: line and exits nonzero unless
# it reached its last check.
#
# Inputs:
#   BWA_MEM3_TESTING — path to a binary built with `make TESTING_BUILD=1`

set -Eeuo pipefail
failed=0
completed=0
trap 'rc=$?; failed=1; echo "FAIL: line $LINENO: $BASH_COMMAND exited $rc"' ERR
export LC_ALL=C

[[ -n "${BWA_MEM3_TESTING:-}" ]] || {
    echo "FAIL: BWA_MEM3_TESTING must be set (a TESTING_BUILD=1 binary)"
    exit 1
}
[[ -x "$BWA_MEM3_TESTING" ]] || {
    echo "FAIL: BWA_MEM3_TESTING=$BWA_MEM3_TESTING is not an executable"
    exit 1
}
BWA_MEM3_TESTING="$(cd "$(dirname "$BWA_MEM3_TESTING")" && pwd)/$(basename "$BWA_MEM3_TESTING")"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

OUT_DIR="$(mktemp -d -t bwamem3-dist-subset-XXXXXX)"
on_exit() {
    local rc=$?
    rm -rf "$OUT_DIR"
    if [[ $completed != 1 ]]; then
        [[ $failed == 1 ]] || echo "FAIL: dist_subset_identity.sh stopped before its last check (status $rc)"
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

# shellcheck source=test/framework/tie_fixture.sh
source "$HERE/../framework/tie_fixture.sh"
tie_fixture_generate . || fail "fixture generation"
"$BWA_MEM3_TESTING" index ref.fa 2> index.err || fail "index" index.err
# -p input: the pairs interleaved; FASTA: read 1 as FASTA.
awk 'NR == FNR { a[NR] = $0; next } { b[FNR] = $0 }
     END { for (i = 1; i <= FNR; i += 4) { for (j = 0; j < 4; j++) print a[i + j]; for (j = 0; j < 4; j++) print b[i + j] } }' \
    r1.fq r2.fq > il.fq
# Mixed -p input: the pairs, but every 7th has no 2nd read and every 50th a 3rd
# read of the same name.
awk '{ rec = (NR % 4 == 1) ? $0 : rec "\n" $0 }
     NR % 4 == 0 { n++; t = int((n - 1) / 2); m = (n - 1) % 2
         if (!(m == 1 && t % 7 == 3)) print rec
         if (m == 1 && t % 50 == 20) print rec }' il.fq > mixed.fq
awk 'NR % 4 == 1 { print ">" substr($0, 2) } NR % 4 == 2 { print }' r1.fq > r1.fa

# Settings no test hook may leak into: every run starts from these.
BASE_ENV=(BWAMEM3_TESTING_DIST= BWAMEM3_TESTING_DIST_INPUT= BWAMEM3_TESTING_DIST_LENGTHS=
    BWAMEM3_TESTING_DIST_BLOCK= BWAMEM3_TESTING_DIST_HOLD= BWAMEM3_TESTING_READ_ID_BASE=
    BWAMEM3_TESTING_ITEM_LOG= BWAMEM3_TESTING_WRITE_DELAY_MS= BWA_MEM3_COHORT_SLICE_ALL=0
    BWA_MEM3_COHORT_SLICES= BWA_MEM3_COHORT_RAMP_RATIO= BWA_MEM3_COHORT_RAMP_FIRST=)
strip_pg() { grep -v '^@PG' "$1" || true; }
# same_as <expected, @PG removed> <SAM file> <what differs>: fail unless the
# file, @PG aside, is the expected text.
same_as() {
    strip_pg "$2" > "$2.nopg"
    if ! cmp -s "$1" "$2.nopg"; then
        diff "$1" "$2.nopg" | head -6 || true
        fail "$3"
    fi
}

# --- (0) driver errors -------------------------------------------------------
# expect_error <tag> <expected stderr text> <env...> -- <mem args...>
expect_error() {
    local tag=$1 want=$2 rc=0
    shift 2
    local envs=()
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    env "${BASE_ENV[@]}" "${envs[@]}" "$BWA_MEM3_TESTING" mem -t 2 ref.fa "$@" > "$tag.out" 2> "$tag.err" || rc=$?
    [[ $rc -eq 1 ]] || fail "$tag: exit status $rc, expected 1" "$tag.err"
    grep -qF -- "$want" "$tag.err" || fail "$tag: no '$want'" "$tag.err"
}
expect_error err.dist "ERROR: BWAMEM3_TESTING_DIST=2/2 is not <rank>/<ranks>" BWAMEM3_TESTING_DIST=2/2 -- r1.fq r2.fq
expect_error err.dist.sign "ERROR: BWAMEM3_TESTING_DIST=+0/2 is not <rank>/<ranks>" BWAMEM3_TESTING_DIST=+0/2 -- \
    -o err.dist.sign.sam r1.fq r2.fq
expect_error err.block "ERROR: BWAMEM3_TESTING_DIST_BLOCK=+4096 is not a power of two" BWAMEM3_TESTING_DIST=0/2 \
    BWAMEM3_TESTING_DIST_BLOCK=+4096 -- -o err.block.sam r1.fq r2.fq
expect_error err.hold "ERROR: BWAMEM3_TESTING_DIST_HOLD=0 is not a number of seconds" BWAMEM3_TESTING_DIST=0/2 \
    BWAMEM3_TESTING_DIST_HOLD=0 -- -o err.hold.sam r1.fq r2.fq
expect_error err.no_o "ERROR: BWAMEM3_TESTING_DIST needs -o <path>" BWAMEM3_TESTING_DIST=0/2 -- r1.fq r2.fq
[[ ! -s err.no_o.out ]] || fail "err.no_o: a split run without -o wrote to standard output" err.no_o.err
hooks_error="ERROR: BWAMEM3_TESTING_READ_ID_BASE and BWAMEM3_TESTING_ITEM_LOG cannot be combined with a split run"
expect_error err.hooks "$hooks_error" BWAMEM3_TESTING_DIST=0/2 BWAMEM3_TESTING_READ_ID_BASE=5 -- -o err.hooks.sam r1.fq r2.fq
expect_error err.itemlog "$hooks_error" BWAMEM3_TESTING_DIST=0/2 BWAMEM3_TESTING_ITEM_LOG=err.itemlog.log -- \
    -o err.itemlog.sam r1.fq r2.fq
expect_error err.delay "ERROR: BWAMEM3_TESTING_WRITE_DELAY_MS=x is not an integer" BWAMEM3_TESTING_DIST=0/2 \
    BWAMEM3_TESTING_WRITE_DELAY_MS=x -- -o err.delay.sam r1.fq r2.fq
# Refused before the driver opened anything (no pass-1 files are left).
for tag in err.hooks err.itemlog err.delay; do
    [[ ! -e $tag.sam.r0 && ! -e $tag.sam.header ]] || fail "$tag: the driver opened its output before the refusal" "$tag.err"
done
expect_error err.missing "[E::mem_dist_local] cannot open missing.fq: No such file or directory" \
    BWAMEM3_TESTING_DIST=1/2 -- -o err.missing.sam r1.fq missing.fq
# A long path does not push the reason out of the driver's error line.
long_path=$(printf 'x%.0s' $(seq 1 5000))
expect_error err.longpath "[E::mem_dist_local] cannot open $long_path: " BWAMEM3_TESTING_DIST=0/2 \
    BWAMEM3_TESTING_DIST_LENGTHS="$long_path" -- -o err.longpath.sam r1.fq r2.fq
expect_error err.input "ERROR: BWAMEM3_TESTING_DIST_INPUT=disk is not file or mem" BWAMEM3_TESTING_DIST=0/2 \
    BWAMEM3_TESTING_DIST_INPUT=disk -- -o err.input.sam r1.fq r2.fq
gzip -c r2.fq > r2.fq.gz
expect_error err.gzip "r2.fq.gz: BWAMEM3_TESTING_DIST needs uncompressed input" BWAMEM3_TESTING_DIST=0/2 -- \
    -o err.gzip.sam r1.fq r2.fq.gz
# A FIFO input is refused without waiting for a writer: a run still going
# after 20 s is killed and the leg fails.
mkfifo in.fifo
rc=0
env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=0/2 "$BWA_MEM3_TESTING" mem -t 2 -o err.fifo.sam ref.fa r1.fq in.fifo \
    > err.fifo.out 2> err.fifo.err &
pid=$!
for _ in $(seq 1 200); do
    kill -0 "$pid" 2> /dev/null || break
    sleep 0.1
done
blocked=0
if kill -0 "$pid" 2> /dev/null; then
    blocked=1
    kill "$pid" 2> /dev/null || true
fi
wait "$pid" || rc=$?
[[ $blocked -eq 0 ]] || fail "err.fifo: the run waited for a writer on the FIFO input" err.fifo.err
[[ $rc -eq 1 ]] || fail "err.fifo: exit status $rc, expected 1" err.fifo.err
grep -qF "in.fifo: BWAMEM3_TESTING_DIST needs regular input files" err.fifo.err \
    || fail "err.fifo: no 'needs regular input files'" err.fifo.err
echo "PASS: malformed settings, a split run without -o or with a test hook, a missing input and a FIFO input each stop with an error"

# An output file of the driver's own that is one of the read inputs (by name,
# or a hard link to it) is refused before any output is opened, and the input
# is left as it was: pass 1's rank text, lengths file and (rank 0) header, and
# pass 2's -o file.
# alias_error <tag> <input file to make> <input number> <env...> -- <mem args...>
alias_error() {
    local tag=$1 input=$2 num=$3
    shift 3
    expect_error "$tag" "[E::mem_dist_local] $input is read input $num; refusing to write to it" "$@"
    cmp -s r2.fq "$input" || fail "$tag: the input was changed before the refusal" "$tag.err"
}
cp r2.fq al.sam.r0
alias_error err.alias.text al.sam.r0 2 BWAMEM3_TESTING_DIST=0/2 -- -o al.sam r1.fq al.sam.r0
cp r2.fq al.sam.r1.lengths
alias_error err.alias.lengths al.sam.r1.lengths 2 BWAMEM3_TESTING_DIST=1/2 -- -o al.sam r1.fq al.sam.r1.lengths
[[ ! -e al.sam.r1 ]] || fail "err.alias.lengths: the rank text was opened before the refusal" err.alias.lengths.err
cp r2.fq al.sam.header
alias_error err.alias.header al.sam.header 2 BWAMEM3_TESTING_DIST=0/2 -- -o al.sam r1.fq al.sam.header
[[ ! -e al.sam.r0.lengths ]] || fail "err.alias.header: the lengths file was opened before the refusal" err.alias.header.err
cp r2.fq al.pass2.fq
# main_mem's own check names this one first, as in an ordinary run.
expect_error err.alias.pass2 "ERROR: the output file 'al.pass2.fq' (-o/-f) is the same file as the input 'al.pass2.fq'" \
    BWAMEM3_TESTING_DIST=0/2 BWAMEM3_TESTING_DIST_LENGTHS=no.such.table -- -o al.pass2.fq r1.fq al.pass2.fq
cmp -s r2.fq al.pass2.fq || fail "err.alias.pass2: the input was changed before the refusal" err.alias.pass2.err
cp r2.fq al.link.src
ln al.link.src al.hl.sam.r0
alias_error err.alias.link al.hl.sam.r0 1 BWAMEM3_TESTING_DIST=0/2 -- -o al.hl.sam al.link.src r1.fq
echo "PASS: an output file of the driver's own that is a read input, by name or hard link, is refused and the input kept"

# Two of pass 1's own files that are one file (a hard link here) are refused
# before either is truncated: the rank text and its lengths, and rank 0's
# header and its rank text.
# self_alias <tag> <file to keep> <link to it> <rank> <output>
self_alias() {
    local tag=$1 keep=$2 link=$3 r=$4 out=$5
    printf 'an earlier run left this\n' > "$keep"
    cp "$keep" "$tag.before"
    ln "$keep" "$link"
    expect_error "$tag" "[E::mem_dist_local] $link is $keep; refusing to write both to one file" \
        BWAMEM3_TESTING_DIST="$r/2" -- -o "$out" r1.fq r2.fq
    cmp -s "$tag.before" "$keep" || fail "$tag: the file was changed before the refusal" "$tag.err"
}
self_alias err.self.lengths sa1.sam.r1 sa1.sam.r1.lengths 1 sa1.sam
self_alias err.self.header sa2.sam.r0 sa2.sam.header 0 sa2.sam
# Another rank's files: rank 1's text that is rank 0's, and rank 1's lengths
# that is rank 0's header.
self_alias err.self.rank sa4.sam.r0 sa4.sam.r1 1 sa4.sam
self_alias err.self.rankhdr sa5.sam.header sa5.sam.r1.lengths 1 sa5.sam
# A pass-1 file that is the existing -o file (here the lengths, a hard link
# to it) is refused, and that file left as it was.
printf 'an existing output\n' > sa3.sam
cp sa3.sam err.self.out.before
ln sa3.sam sa3.sam.r1.lengths
expect_error err.self.out "[E::mem_dist_local] sa3.sam.r1.lengths is sa3.sam, which pass 1 does not write; refusing to write to it" \
    BWAMEM3_TESTING_DIST=1/2 -- -o sa3.sam r1.fq r2.fq
cmp -s err.self.out.before sa3.sam || fail "err.self.out: the -o file was changed before the refusal" err.self.out.err
# The -o name is a dangling symbolic link to a file pass 1 creates (rank 0's
# header): refused once that file exists, before anything is written.
ln -s sa6.sam.header sa6.sam
expect_error err.self.dangling "[E::mem_dist_local] sa6.sam.header is sa6.sam, which pass 1 does not write; refusing to write to it" \
    BWAMEM3_TESTING_DIST=0/2 -- -o sa6.sam r1.fq r2.fq
[[ ! -s sa6.sam.header ]] || fail "err.self.dangling: the header was written before the refusal" err.self.dangling.err
echo "PASS: a pass-1 file that is another of its own, another rank's or the -o file is refused before any is truncated"

# leg <tag> <K> <input kind file|mem> <block> <env...> -- <mem args...>
leg() {
    local tag=$1 k=$2 kind=$3 block=$4
    shift 4
    local envs=()
    while [[ $1 != -- ]]; do
        envs+=("$1")
        shift
    done
    shift
    local args=("$@") n r b word=file
    [[ $kind == file ]] || word=memory
    env "${BASE_ENV[@]}" ${envs[@]+"${envs[@]}"} "$BWA_MEM3_TESTING" mem -t 3 -K "$k" -o "$tag.ord.sam" ref.fa \
        "${args[@]}" 2> "$tag.ord.err" || fail "$tag: ordinary run" "$tag.ord.err"
    strip_pg "$tag.ord.sam" > "$tag.ord.nopg"
    for n in $RANKS; do
        local out="$tag.R$n.sam" batches=0 busy=0
        # Pass 1, one process at a time.
        for ((r = 0; r < n; r++)); do
            env "${BASE_ENV[@]}" ${envs[@]+"${envs[@]}"} BWAMEM3_TESTING_DIST="$r/$n" BWAMEM3_TESTING_DIST_INPUT="$kind" \
                "$BWA_MEM3_TESTING" mem -v 4 -t 3 -K "$k" -o "$out" ref.fa "${args[@]}" 2> "$out.p1.r$r.err" \
                || fail "$tag: pass 1, rank $r of $n" "$out.p1.r$r.err"
        done
        # The rank's text is exactly its batches: awk ends an unterminated
        # last line with a newline, so the split below cannot see a missing
        # byte on its own.
        for ((r = 0; r < n; r++)); do
            [[ $(wc -c < "$out.r$r") -eq $(awk -F '\t' '$1 != "header" { s += $2 } END { printf "%.0f", s }' "$out.r$r.lengths") ]] \
                || fail "$tag: R=$n: rank $r's text is not the sum of its batch lengths"
        done
        # Merge: the header, then each batch's text in index order. A rank's
        # text holds its batches in order, each a run of whole SAM lines, so
        # the lengths cut it into batches at line ends (a cut inside a line
        # fails here).
        for ((r = 0; r < n; r++)); do
            awk -v lens="$out.r$r.lengths" -v pre="$out.b." '
                BEGIN {
                    while ((getline line < lens) > 0) {
                        split(line, f, "\t")
                        if (f[1] != "header") { nb++; idx[nb] = f[1]; len[nb] = f[2] }
                    }
                    b = 1; used = 0
                    while (b <= nb && len[b] == 0) { printf "" > (pre idx[b]); b++ }
                }
                {
                    if (b > nb) { print "text past the last batch" > "/dev/stderr"; exit 1 }
                    print > (pre idx[b])
                    used += length($0) + 1
                    if (used > len[b]) { print "a batch ends inside a line" > "/dev/stderr"; exit 1 }
                    if (used == len[b]) {
                        close(pre idx[b]); b++; used = 0
                        while (b <= nb && len[b] == 0) { printf "" > (pre idx[b]); b++ }
                    }
                }
                END { if (b <= nb) { print "text short of the lengths" > "/dev/stderr"; exit 1 } }
            ' "$out.r$r" || fail "$tag: R=$n: rank $r's text does not split into its batches"
            batches=$((batches + $(awk '$1 != "header"' "$out.r$r.lengths" | wc -l)))
        done
        cat "$out.header" > "$out.merged"
        for ((b = 0; b < batches; b++)); do
            [[ -f "$out.b.$b" ]] || fail "$tag: R=$n: no rank wrote batch $b"
            cat "$out.b.$b" >> "$out.merged"
        done
        same_as "$tag.ord.nopg" "$out.merged" "$tag: R=$n pass 1: the header and the merged batches differ from the ordinary run"
        # Pass 2: every process at once, into one existing file. With an even
        # R the file starts with stale bytes running 4 KiB past the output's
        # end, which only rank 0 setting the final length removes; with an
        # odd R it starts empty, so the positioned writes extend it.
        if ((n % 2 == 0)); then
            awk -v n="$(($(wc -c < "$out.merged") + 4096))" 'BEGIN {
                k = "xxxxxxxxxxxxxxxx"; for (i = 0; i < 6; i++) k = k k   # 1 KiB
                for (; n >= 1024; n -= 1024) printf "%s", k
                printf "%s", substr(k, 1, n)
            }' > "$out"
        else
            : > "$out"
        fi
        cat "$out".r*.lengths > "$out.table"
        local pids=()
        for ((r = 0; r < n; r++)); do
            env "${BASE_ENV[@]}" ${envs[@]+"${envs[@]}"} BWAMEM3_TESTING_DIST="$r/$n" BWAMEM3_TESTING_DIST_INPUT="$kind" \
                BWAMEM3_TESTING_DIST_LENGTHS="$out.table" BWAMEM3_TESTING_DIST_BLOCK="$block" \
                "$BWA_MEM3_TESTING" mem -v 4 -t 3 -K "$k" -o "$out" ref.fa "${args[@]}" 2> "$out.p2.r$r.err" &
            pids+=($!)
        done
        for ((r = 0; r < n; r++)); do
            wait "${pids[r]}" || fail "$tag: pass 2, rank $r of $n" "$out.p2.r$r.err"
        done
        same_as "$tag.ord.nopg" "$out" "$tag: R=$n pass 2: the file the processes wrote together differs from the ordinary run"
        # Byte for byte, @PG included, and no longer: the pass-1 merge has the
        # same -o path in its @PG, so the two must be the same file.
        [[ $(wc -c < "$out") -eq $(wc -c < "$out.merged") ]] \
            || fail "$tag: R=$n pass 2: the file is $(wc -c < "$out") bytes, the merged pass 1 $(wc -c < "$out.merged")"
        cmp -s "$out.merged" "$out" || fail "$tag: R=$n pass 2: the file differs from the merged pass 1 (@PG included)"
        # Non-vacuity, from each process's own report.
        for ((r = 0; r < n; r++)); do
            for p in p1 p2; do
                grep -qE "^\[M::mem_dist_local\] rank $r of $n \($word segments, pass ${p#p}\): aligned [0-9]+ of $batches batches$" \
                    "$out.$p.r$r.err" || fail "$tag: R=$n $p rank $r: no driver report for $batches batches" "$out.$p.r$r.err"
            done
            if grep -qE 'aligned [1-9][0-9]* of' "$out.p1.r$r.err"; then busy=$((busy + 1)); fi
        done
        [[ $batches -gt $n ]] || fail "$tag: R=$n: only $batches batches; lower -K"
        [[ $n -eq 1 || $busy -ge 2 ]] || fail "$tag: R=$n: fewer than two processes aligned a batch"
        echo "PASS: $tag: R=$n: $batches batches over $busy processes, merged and written together, equal the ordinary run"
    done
}

RANKS="1 2 3 4"
leg pe 200000 file 4096 -- r1.fq r2.fq
leg pe.bigblock 200000 mem 1048576 -- r1.fq r2.fq
RANKS="1 3"
leg interleaved 200000 mem 4096 -- -p il.fq
# -p with a second file: every rank ignores the file, and rank 0 alone says so.
for r in 0 1; do
    env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST="$r/2" "$BWA_MEM3_TESTING" mem -t 3 -K 200000 -o p.r2.sam ref.fa \
        -p il.fq r2.fq 2> "p.r2.r$r.err" || fail "p.r2: rank $r of 2" "p.r2.r$r.err"
done
grep -qF "the second query file is ignored" p.r2.r0.err || fail "p.r2: rank 0 did not say the 2nd file is ignored" p.r2.r0.err
if grep -qF "the second query file is ignored" p.r2.r1.err; then fail "p.r2: rank 1 repeated the warning" p.r2.r1.err; fi
echo "PASS: -p with a second file: rank 0 alone warns that it is ignored"
# Mixed -p input: pairs, reads with no mate, and names seen three times. A
# batch ends after a whole template, and a tie is broken by the template's place
# in the input (under --compat=bwa-mem by the read's), which a rank knows only from
# the scan. The small -K gives many batches, some of which end in a read with no
# mate: the rank's reader must end them there and not wait for a next record.
RANKS="2 3"
leg smart 20000 file 4096 -- -p mixed.fq
leg smart.big 200000 mem 4096 -- -p mixed.fq
leg smart.compat 200000 mem 4096 -- -p --compat=bwa-mem mixed.fq
if cmp -s smart.big.ord.nopg smart.compat.ord.nopg; then
    fail "smart: --compat=bwa-mem breaks no tie differently; the fixture does not test the numbering"
fi
leg smart.sliced 200000 file 4096 BWA_MEM3_COHORT_SLICE_ALL=1 -- --cohort-slices 3 -p mixed.fq
RANKS="1 3"
leg se 100000 file 4096 -- r1.fq
leg fasta 100000 mem 4096 -- r1.fa
RANKS="2 3"
leg pe.sliced 200000 file 4096 BWA_MEM3_COHORT_SLICE_ALL=1 -- --cohort-slices 3 r1.fq r2.fq
# The read step writes each single-end slice as a whole item of its own (never
# a partial slice), so a rank adds up a batch's items before it cuts the
# batch's text. The read step's slice: field shows the batches really were read
# in slices.
leg se.sliced 200000 mem 4096 BWA_MEM3_COHORT_SLICE_ALL=1 -- --cohort-slices 3 r1.fq
for n in $RANKS; do
    cat se.sliced.R"$n".sam.p1.r*.err > "se.sliced.R$n.p1.err"
    grep -q ', slice: [0-9]' "se.sliced.R$n.p1.err" || fail "se.sliced: R=$n: no rank read a slice" "se.sliced.R$n.p1.err"
done
echo "PASS: se.sliced: the ranks read single-end batches in slices"
# At this -K the paired input ends exactly where the last batch's second slice
# ends (as in item_hooks.sh), so a read-less item flushes that batch.
RANKS="2"
leg pe.flush 607200 mem 4096 BWA_MEM3_COHORT_SLICE_ALL=1 -- --cohort-slices 3 r1.fq r2.fq
flushed=0
for f in pe.flush.R*.sam.p1.r*.err; do
    if awk '/read_chunk:/ { if (slice && / nseq: 0$/) found = 1; slice = /\(cohort slice\)$/ } END { exit !found }' "$f"; then
        flushed=1
    fi
done
[[ $flushed -eq 1 ]] || fail "pe.flush: no rank read a read-less item; pick a -K that ends the input on a slice boundary"
echo "PASS: pe.flush: the rank with the last batch flushed it with a read-less item"

# Each request for a batch held until every earlier batch is handed on: the
# pipeline must align and write them meanwhile, or the request times out. Each
# rank hands on its first batch only once the read step has asked for the
# next, so that request waits whatever the threads' timing.
RANKS="2"
leg pe.hold 200000 file 4096 BWAMEM3_TESTING_DIST_HOLD=60 -- r1.fq r2.fq
held=0
for f in pe.hold.R2.sam.p[12].r*.err; do
    n=$(awk '/next_batch waited for an earlier batch/ { print $(NF - 1) }' "$f")
    [[ -n $n ]] || fail "pe.hold: no report of the held requests" "$f"
    held=$((held + n))
done
[[ $held -gt 0 ]] || fail "pe.hold: no request for a batch waited for an earlier one; the hold was not exercised"
echo "PASS: pe.hold: $held requests for a batch waited for earlier batches to be written, and the output is the same"

# A lengths table that lists a batch or the header twice (a stale or doubled
# file), misses a batch, or gives the header another length is refused. The
# tables come from a pass 1 run with the same arguments, so the header (whose
# @PG holds them) has the length they give.
for r in 0 1; do
    env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST="$r/2" "$BWA_MEM3_TESTING" mem -t 2 -K 200000 -o tbl.sam ref.fa r1.fq r2.fq \
        2> "tbl.r$r.err" || fail "tbl: pass 1, rank $r of 2" "tbl.r$r.err"
done
table_error() { # <tag> <expected message> <lengths files...>
    local tag=$1 want=$2 rc=0
    shift 2
    cat "$@" > "$tag.table"
    : > tbl.sam
    env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=1/2 BWAMEM3_TESTING_DIST_LENGTHS="$tag.table" "$BWA_MEM3_TESTING" mem \
        -t 2 -K 200000 -o tbl.sam ref.fa r1.fq r2.fq 2> "$tag.err" || rc=$?
    [[ $rc -eq 1 ]] || fail "$tag: exit status $rc, expected 1" "$tag.err"
    grep -qF -- "$want" "$tag.err" || fail "$tag: no '$want'" "$tag.err"
}
table_error table.batch2 "is listed more than once" tbl.sam.r0.lengths tbl.sam.r1.lengths tbl.sam.r1.lengths
table_error table.header2 "more than one header line" tbl.sam.r0.lengths tbl.sam.r0.lengths tbl.sam.r1.lengths
table_error table.missing "the lengths table has" tbl.sam.r0.lengths
awk -F '\t' -v OFS='\t' '$1 == "header" { $2 = $2 + 1 } { print }' tbl.sam.r0.lengths > header.off.lengths
table_error table.header.len "the lengths table says" header.off.lengths tbl.sam.r1.lengths
# Lengths whose sum passes the largest file offset: on three ranks, batches 0
# and 1 at INT64_MAX wrap batch 2's offset to two bytes before the header's
# end. Rank 2's own lengths are right, so only the table check stops it from
# writing over the header.
for r in 0 1 2; do
    env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST="$r/3" "$BWA_MEM3_TESTING" mem -t 2 -K 200000 -o wrap.sam ref.fa \
        r1.fq r2.fq 2> "wrap.r$r.err" || fail "wrap: pass 1, rank $r of 3" "wrap.r$r.err"
done
awk -F '\t' -v OFS='\t' '$1 == "0" { $2 = "9223372036854775807" } { print }' wrap.sam.r0.lengths > wrap.r0.big
awk -F '\t' -v OFS='\t' '$1 == "1" { $2 = "9223372036854775807" } { print }' wrap.sam.r1.lengths > wrap.r1.big
cat wrap.r0.big wrap.r1.big wrap.sam.r2.lengths > wrap.table
cp wrap.sam.header wrap.sam
rc=0
env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=2/3 BWAMEM3_TESTING_DIST_LENGTHS=wrap.table "$BWA_MEM3_TESTING" mem \
    -t 2 -K 200000 -o wrap.sam ref.fa r1.fq r2.fq 2> table.wrap.err || rc=$?
[[ $rc -eq 1 ]] || fail "table.wrap: exit status $rc, expected 1" table.wrap.err
grep -qF "past the largest file offset" table.wrap.err || fail "table.wrap: no 'past the largest file offset'" table.wrap.err
cmp -s wrap.sam.header wrap.sam || fail "table.wrap: rank 2 wrote into the output before refusing the table"
# Rank 0 with a table that misses an interior batch (batch 1, of more than
# two): refused after the header is captured, and the existing output is left
# as it was (the header is written only once the whole table is checked).
n_tbl=$(cat tbl.sam.r0.lengths tbl.sam.r1.lengths | grep -vc '^header')
[[ $n_tbl -ge 3 ]] || fail "table.interior: the input has $n_tbl batches; it needs 3 or more"
cat tbl.sam.r0.lengths tbl.sam.r1.lengths | awk -F '\t' '$1 != "1"' > interior.table
# The same -o path as pass 1, whose @PG line (in the header) holds it.
printf 'existing output\n' > tbl.sam
cp tbl.sam interior.before
rc=0
env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=0/2 BWAMEM3_TESTING_DIST_LENGTHS=interior.table "$BWA_MEM3_TESTING" mem \
    -t 2 -K 200000 -o tbl.sam ref.fa r1.fq r2.fq 2> table.interior.err || rc=$?
[[ $rc -eq 1 ]] || fail "table.interior: exit status $rc, expected 1" table.interior.err
grep -qF "the lengths table has no batch 1" table.interior.err \
    || fail "table.interior: no 'the lengths table has no batch 1'" table.interior.err
cmp -s interior.before tbl.sam || fail "table.interior: rank 0 wrote the header before refusing the table"
# The pass-2 output is the lengths table itself, through a hard link: refused
# before any write, so the table stays for the other ranks and a retry.
rm -f tbl.sam tbl.alias
cat tbl.sam.r0.lengths tbl.sam.r1.lengths > tbl.sam
ln tbl.sam tbl.alias
cp tbl.sam alias.before
rc=0
env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=1/2 BWAMEM3_TESTING_DIST_LENGTHS=tbl.alias "$BWA_MEM3_TESTING" mem \
    -t 2 -K 200000 -o tbl.sam ref.fa r1.fq r2.fq 2> table.alias.err || rc=$?
[[ $rc -eq 1 ]] || fail "table.alias: exit status $rc, expected 1" table.alias.err
grep -qF "tbl.sam is the lengths table tbl.alias; refusing to write to it" table.alias.err \
    || fail "table.alias: no refusal naming the table" table.alias.err
cmp -s alias.before tbl.alias || fail "table.alias: the lengths table was written"
rm -f tbl.alias
# The pass-2 output is one of pass 1's files (rank 0's text, through a hard
# link): refused before any write, and that file kept.
cat tbl.sam.r0.lengths tbl.sam.r1.lengths > p2.table
rm -f tbl.sam
ln tbl.sam.r0 tbl.sam
cp tbl.sam.r0 p2.r0.before
rc=0
env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=1/2 BWAMEM3_TESTING_DIST_LENGTHS=p2.table "$BWA_MEM3_TESTING" mem \
    -t 2 -K 200000 -o tbl.sam ref.fa r1.fq r2.fq 2> table.pass1.err || rc=$?
[[ $rc -eq 1 ]] || fail "table.pass1: exit status $rc, expected 1" table.pass1.err
grep -qF "[E::mem_dist_local] tbl.sam is tbl.sam.r0; refusing to write both to one file" table.pass1.err \
    || fail "table.pass1: no refusal naming the pass-1 file" table.pass1.err
cmp -s p2.r0.before tbl.sam.r0 || fail "table.pass1: rank 0's pass-1 text was written"
rm -f tbl.sam
echo "PASS: a lengths table that lists a batch or the header twice, misses a batch, has another header length, sums past the largest file offset or is the output itself, and an output that is a pass-1 file, are refused before rank 0 writes"

# --- (4) modes ------------------------------------------------------------------
# Refused on both ranks, by rank 0's message alone, before the driver opened any
# file of pass 1 (-o itself is only written in pass 2).
refused() { # <tag> <expected message> <mem args...>
    local tag=$1 want=$2 r rc f
    shift 2
    for r in 0 1; do
        rc=0
        env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=$r/2 "$BWA_MEM3_TESTING" mem -t 2 -o "$tag.sam" ref.fa "$@" \
            > /dev/null 2> "$tag.r$r.err" || rc=$?
        [[ $rc -eq 1 ]] || fail "$tag: rank $r: exit status $rc, expected 1" "$tag.r$r.err"
        for f in "$tag.sam" "$tag.sam.r$r" "$tag.sam.r$r.lengths" "$tag.sam.header"; do
            [[ ! -e $f ]] || fail "$tag: rank $r: $f was opened before the refusal" "$tag.r$r.err"
        done
    done
    [[ $(grep -cxF "ERROR: $want; run it as a single process" "$tag.r0.err" || true) -eq 1 ]] \
        || fail "$tag: not exactly one 'ERROR: $want; run it as a single process' line" "$tag.r0.err"
    rc=0
    grep -qF -- "$want" "$tag.r1.err" || rc=$?
    [[ $rc -ne 0 ]] || fail "$tag: rank 1 repeated the refusal" "$tag.r1.err"
    [[ $rc -eq 1 ]] || fail "$tag: cannot check rank 1 stderr (grep exit $rc)" "$tag.r1.err"
}
refused refuse.bam "--bam cannot be split over several processes" --bam=0 r1.fq r2.fq
refused refuse.meth "--meth cannot be split over several processes" --meth r1.fq r2.fq
refused refuse.legacy "--legacy-reader cannot be split over several processes" --legacy-reader r1.fq r2.fq
printf 'RGID,Read1File,Read2File\nx,r1.fq,r2.fq\n' > rows.csv
refused refuse.list "--fastq-list cannot be split over several processes" --fastq-list rows.csv
# The chain cap's automatic window (--fast, or --extend-mate-concordant with a
# cap) on two files without a fixed insert size comes from the batch before.
carried="--fast (or --extend-mate-concordant without a value) on two read files cannot be split over several processes unless -I or --insert-size-file is set"
refused refuse.fast "$carried" --fast r1.fq r2.fq
refused refuse.fast.cap "$carried" --fast --max-extend-chains 5 --extend-mate-concordant r1.fq r2.fq
refused refuse.emc.cap "$carried" --extend-mate-concordant --max-extend-chains 5 r1.fq r2.fq
echo "PASS: --bam, --meth, --legacy-reader, --fastq-list, and --fast or a capped --extend-mate-concordant without a fixed insert size, are refused on two processes, by rank 0's message, before any output is opened"

env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=0/1 "$BWA_MEM3_TESTING" mem -v 4 -t 3 -K 200000 -o legacy1.sam ref.fa \
    --legacy-reader r1.fq r2.fq 2> legacy1.err || fail "legacy1: --legacy-reader on one process" legacy1.err
grep -qF "running unsplit" legacy1.err || fail "legacy1: no report of the unsplit run" legacy1.err
same_as pe.ord.nopg legacy1.sam "legacy1: --legacy-reader on one process differs from the ordinary run"
env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=0/1 "$BWA_MEM3_TESTING" mem -v 4 -t 3 -K 200000 ref.fa \
    --legacy-reader r1.fq r2.fq > legacy1.stdout.sam 2> legacy1.stdout.err \
    || fail "legacy1.stdout: --legacy-reader on one process without -o" legacy1.stdout.err
grep -qF "running unsplit" legacy1.stdout.err || fail "legacy1.stdout: no report of the unsplit run" legacy1.stdout.err
same_as pe.ord.nopg legacy1.stdout.sam "legacy1.stdout: --legacy-reader on one process to standard output differs from the ordinary run"
# The driver's own settings are not read on a run that does not use it: a
# malformed one does not stop it.
for bad in BWAMEM3_TESTING_DIST_BLOCK=+4096 BWAMEM3_TESTING_DIST_HOLD=0 BWAMEM3_TESTING_DIST_INPUT=disk; do
    env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=0/1 "$bad" "$BWA_MEM3_TESTING" mem -v 4 -t 3 -K 200000 \
        -o legacy1.bad.sam ref.fa --legacy-reader r1.fq r2.fq 2> legacy1.bad.err \
        || fail "legacy1.bad: --legacy-reader on one process stopped on $bad" legacy1.bad.err
    same_as pe.ord.nopg legacy1.bad.sam "legacy1.bad: --legacy-reader on one process with $bad differs from the ordinary run"
done
echo "PASS: --legacy-reader on one process runs unsplit and writes the ordinary output, to -o or standard output, whatever the driver's settings"

# Input an ordinary run refuses is refused by the scan with the same words,
# whichever rank reads it, before any output.
printf '@HD\tVN:1.6\n@SQ\tSN:chrT\tLN:60000\nq\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n' > in.sam
head -n 31996 r2.fq > short2.fq # one record short
bad_input() {                   # <tag> <expected message> <reads...>
    local tag=$1 want=$2 r rc
    shift 2
    rc=0
    env "${BASE_ENV[@]}" "$BWA_MEM3_TESTING" mem -t 2 -K 200000 -o "$tag.ord.sam" ref.fa "$@" 2> "$tag.ord.err" || rc=$?
    [[ $rc -eq 1 ]] || fail "$tag: the ordinary run exited $rc, expected 1" "$tag.ord.err"
    grep -qF -- "$want" "$tag.ord.err" || fail "$tag: the ordinary run printed no '$want'" "$tag.ord.err"
    for r in 0 1; do
        expect_error "$tag.r$r" "$want" BWAMEM3_TESTING_DIST="$r/2" -- -K 200000 -o "$tag.sam" "$@"
        [[ ! -s $tag.sam.r$r ]] || fail "$tag: rank $r wrote batches of a refused input" "$tag.r$r.err"
    done
}
bad_input in.sam "input \`in.sam' is SAM, not FASTQ or FASTA. Convert it with samtools" in.sam
bad_input in.sam2 "input \`in.sam' is SAM, not FASTQ or FASTA. Convert it with samtools" r1.fq in.sam
bad_input uneven2 "the 2nd file has fewer sequences: it holds 7999" r1.fq short2.fq
bad_input uneven1 "the 1st file has fewer sequences: it holds 7999" short2.fq r1.fq
echo "PASS: SAM input and files with different numbers of reads are refused as in the ordinary run"

# A line between records that is not a record (which the ordinary reader
# skips) at a batch border: refused by the scan, before any output, with the
# byte and the batch; the ordinary run takes the input.
border_prog='NR > 1 && NR % 4 == 1 { print "junk" } { print }'
awk "$border_prog" r1.fq > junk1.fq
awk "$border_prog" r2.fq > junk2.fq
env "${BASE_ENV[@]}" "$BWA_MEM3_TESTING" mem -t 3 -K 200000 -o junk.ord.sam ref.fa junk1.fq junk2.fq 2> junk.ord.err \
    || fail "junk: the ordinary run refused lines between records" junk.ord.err
echo 'keep output' > junk.sam
rc=0
env "${BASE_ENV[@]}" BWAMEM3_TESTING_DIST=0/2 "$BWA_MEM3_TESTING" mem -t 3 -K 200000 -o junk.sam ref.fa \
    junk1.fq junk2.fq 2> junk.err || rc=$?
[[ $rc -eq 1 ]] || fail "junk: a split run over lines between records exited $rc, not 1" junk.err
grep -qE "junk1\.fq: batch [0-9]+ would start at byte [0-9]+ with a line that is not a record" junk.err \
    || fail "junk: no error naming the input, batch and byte" junk.err
# Pass 1 opens its own files before the scan; no batch text reaches them.
[[ $(cat junk.sam) == 'keep output' && ! -s junk.sam.r0 ]] || fail "junk: the refused run wrote output" junk.err
echo "PASS: a line between records at a batch border is refused before any output"
# The same line before the first record is skipped, as the ordinary reader
# skips it: the split run takes the input.
for i in 1 2; do
    {
        echo junk
        cat "r$i.fq"
    } > "pre$i.fq"
done
saved_ranks=$RANKS
RANKS="1 3"
leg pe.preamble 200000 file 4096 -- pre1.fq pre2.fq
RANKS=$saved_ranks

RANKS="2"
env "${BASE_ENV[@]}" "$BWA_MEM3_TESTING" pestat -n 2000 -o ins.tsv ref.fa r1.fq r2.fq 2> ins.err || fail "pestat" ins.err
leg insfile 200000 mem 4096 -- --insert-size-file ins.tsv r1.fq r2.fq

# The --fast runs that may be split, on reads whose records depend on the chain
# cap's mate window (fixed_insert_fixture.sh: a mate's other copies lie between
# the insert-size bound, about 340, and the 1000 bp fallback): 4 batches.
mkdir fixed && cd fixed
# shellcheck source=test/framework/fixed_insert_fixture.sh
source "$HERE/../framework/fixed_insert_fixture.sh"
fixed_insert_make_fixture || fail "fixed-insert fixture generation"
FIXED_PAIRS=10000 FIXED_K=500000 # 2 Mbp
for f in r1 r2 il; do
    n=$((FIXED_PAIRS * 4))
    [[ $f != il ]] || n=$((n * 2))
    head -n "$n" "$f.fq" > "$f.head.fq"
    mv "$f.head.fq" "$f.fq"
done
"$BWA_MEM3_TESTING" index ref.fa 2> index.err || fail "index of the fixed-insert fixture" index.err
env "${BASE_ENV[@]}" "$BWA_MEM3_TESTING" pestat -n 2000 -o ins.tsv ref.fa r1.fq r2.fq 2> ins.err || fail "pestat" ins.err
leg fast.I "$FIXED_K" file 4096 -- --fast -I 300,25 r1.fq r2.fq
leg fast.insfile "$FIXED_K" file 4096 -- --fast --insert-size-file ins.tsv r1.fq r2.fq
leg fast.smart "$FIXED_K" mem 4096 -- --fast -p il.fq
leg fast.se $((FIXED_K / 2)) mem 4096 -- --fast r1.fq
leg fast.nocap "$FIXED_K" mem 4096 -- --fast --max-extend-chains 0 r1.fq r2.fq
leg fast.window "$FIXED_K" mem 4096 -- --fast --extend-mate-concordant=1000 r1.fq r2.fq
leg emc "$FIXED_K" mem 4096 -- --extend-mate-concordant r1.fq r2.fq
RANKS="1"
leg fast "$FIXED_K" mem 4096 -- --fast r1.fq r2.fq
# The fixture shows a window lost or carried between batches. Rank 1 starts at
# the 2nd batch, so that batch must differ between the fallback window and each
# run whose window is the insert-size bound.
second_batch() { # <records>: those of the 2nd batch's pairs
    awk -F'\t' -v n=$((FIXED_K / 200)) '!/^@/ { p = substr($1, 2) + 0; if (p >= n && p < 2 * n) print }' "$1"
}
second_batch fast.window.ord.nopg > window.b2
[[ -s window.b2 ]] || fail "no records of the 2nd batch"
for tag in fast.I fast.insfile fast; do
    second_batch "$tag.ord.nopg" > "$tag.b2"
    if cmp -s window.b2 "$tag.b2"; then
        fail "$tag: the 2nd batch is the same with the 1000 bp fallback window; the fixture cannot show a wrong window"
    fi
done
echo "PASS: the mate window changes the fixture's 2nd batch, the first one of rank 1"
cd "$OUT_DIR"

completed=1
echo "PASS: dist_subset_identity"
