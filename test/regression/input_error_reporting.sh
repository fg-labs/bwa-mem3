#!/usr/bin/env bash
# Regression: input errors of the first slice (and the read step's own
# stderr lines) are reported as they were before the first slice was read
# ahead.
#
# With the fast reader and local or stdin inputs, `mem` opens its inputs and
# reads the first slice on a helper thread while the index loads (or, where
# BWA_MEM3_PREREAD_HOLD holds it, as soon as the load is over). The reader's
# messages from that read are held back and printed when the pipeline takes
# the slice. A malformed record there does not exit at once: the reader
# records the error and returns no reads, which looks exactly like a clean end
# of input unless the held error is replayed. The oracle is pinned, not a
# second binary: messages and exit statuses that do not depend on the
# read-ahead. The legs that check that it ran need it, and its `-v 4` lines:
# every `engaged ... yes` leg (a local file, a pair, stdin, a gzip file, a
# BGZF file with and without BWA_MEM3_BGZF_THREADS=2, process substitution,
# FIFOs whose writers start late), the `[0000] bgzf_threads:` checks (which
# also need a build that prints that line), the BWA_MEM3_PREREAD_HOLD legs,
# and the `read_ahead_ran` checks on the truncated gzip and BGZF legs. Every
# other leg passes against a build without the read-ahead too.
#
#   - the read-ahead runs (its `-v 4` line, which says the slice was read
#     "after the index load" when BWA_MEM3_PREREAD_HOLD or the host default
#     held the read, and "during" it otherwise) for a local file, a gzip and a
#     BGZF file (serial and with decode workers, whose start its `-v 4` line
#     reports), stdin, process substitution and named FIFOs whose writers
#     start late, and not for a `<cmd` input or under --legacy-reader, so the
#     legs below exercise it; the process-substitution and FIFO runs give the
#     plain files' records, and so does a BGZF block followed by a plain gzip
#     member, or by a member whose extra field is malformed (serial, with
#     decode workers, and under --legacy-reader); BWA_MEM3_PREREAD_HOLD=0 and =1 give the same
#     records, and a bad value is reported;
#   - a malformed record in the first slice (single-end at -t 1 and -t 4,
#     record 0 or, with -C and comments, record 5; paired-end with the bad
#     record first in either file; on stdin; while draining the 2nd file
#     after an empty 1st file), and a gzip or BGZF input truncated mid-way
#     (BGZF read serially and by decode workers): exit 1 with the reader's
#     error as the last stderr line, the SAM header on stdout and no
#     alignment records -- never an empty run that exits 0;
#   - a malformed record in a later batch (-K): exit 1, error last, the
#     record numbered from the start of the file; and in a later batch of pairs at -t 4 with stdout read late, while the workers
#     still align the batch before it: exit 1 with the one error last and
#     the SAM text ending on a whole line (a whole record if it holds any),
#     on 20 runs, and on 10 more under
#     --legacy-reader (5 and 3 off macOS), and 10 more (3) under
#     --legacy-reader with a gzip CRC error at the end of R1; mates with
#     different names in a later batch, which several workers find at once:
#     the same, on 10 runs (5 off macOS); and the same for the rows of a
#     --fastq-list, naming the row: a malformed record (both readers), mates
#     with different names and a cut .gz (--legacy-reader) in the second;
#   - a malformed record in a later single-end slice of the first batch: exit
#     1, error last, and the records of the slices before it written, in order;
#   - --legacy-reader (no read-ahead) with a malformed first record: exit 1
#     with bseq_read_orig's error last;
#   - a FASTQ that ends inside a record's header or sequence line, before its
#     '+' line, after complete FASTQ records (#874): cut inside the sequence,
#     at its end, after the header line, inside the header, and at the '@';
#     single-end, the 2nd file of a pair, the 2nd file while draining after
#     the 1st ended, -p (inside the sequence and at the '@'), gzip, and in
#     a later -K batch, each under both readers: exit 1 with the reader's
#     error last, naming the cut record (record 20), as for a cut inside the
#     quality line; '@'-headed FASTA (no '+' line anywhere, with and without
#     a final newline), a FASTQ whose only record is cut (which cannot be told
#     from it), and a FASTQ and a FASTA whose last line has no newline: exit
#     0, every record, under both readers;
#   - paired files with different read counts, either file shorter, with
#     and without --legacy-reader, and with an empty 1st file (the error
#     comes from the read-ahead itself): exit 1 with the "fewer sequences"
#     error last, the SAM header and no records; when either file ends at a
#     -K batch boundary (-t 1): exit 1, error last, and the 1st batch's 20
#     records, the same as from files of 10 reads each;
#   - --legacy-reader with a .gz mate cut short and an intact other mate
#     (zlib reports the cut as end of file): exit 1 with the decode error
#     for the cut file last, not "fewer sequences";
#   - a .gz with a wrong length trailer, single-end, with -p and as the 2nd
#     file, under both readers: exit 1 with the decode error last;
#   - SAM (with and without a header, gzipped, a header alone, and alignment
#     lines longer than the reader's first buffer), BAM and CRAM as read input
#     (#1045), as a file, on stdin, as the 2nd file and with -p, under both
#     readers: exit 1 with an error last that names the file, however long its
#     path, and its format;
#     gzip, BGZF and piped FASTQ, an empty file, and FASTQ whose first read is
#     named HD, SQ, RG, PG or CO with a tag comment are still accepted;
#   - where the held lines print: a settings warning after the index load
#     and before the pipeline set-up ends, the first `read_chunk` line, and
#     the `[M::kt_pipeline] read N sequences` line text unchanged;
#   - -p with a second file: the "second query file is ignored" warning;
#   - an R2 that exists but cannot be opened: exit 1 with the open error
#     (skipped as root);
#   - --alt-project with a `.alt` that has no usable line, an error raised
#     after the index load while the first slice read during the load
#     (BWA_MEM3_PREREAD_HOLD=0) is held: exit 1 with the error last. The
#     return drops that slice and closes the readers the read-ahead opened;
#     on the ASan build (CI) LeakSanitizer fails the run if it does not;
#   - an -o file that cannot be opened while the BGZF decode workers' set-up
#     is stalled in its fstat of the input (interposed, 8 s): the error and
#     exit 1 come before the stall ends; with an output that opens, at -v 4,
#     the decode-workers line waits for the stalled set-up and follows the
#     output open, and the records match a run without the stall (where the
#     interposer cannot replace stat or fstat, glibc before 2.33, the stat and
#     fstat legs report SKIP:);
#   - an output file that cannot be opened (SAM and --bam), and a missing
#     index, while stdin stays open after its first reads: the error comes at
#     once, not after the producer closes stdin. The read-ahead reads the
#     first slice in full before it returns, so with stdin held open it is
#     still blocked when the error comes, and the run must not wait for it;
#   - a `<cmd` input is not opened before the load: an index load failure
#     (one that exits, and a truncated index file) never starts its producer,
#     nor does R2's when R1 cannot be opened; after an output open failure
#     the producer that was started is not left running;
#   - a `<cmd` producer that has closed its stdout and stays alive is not
#     left running after an input error raised inside the reader, with and
#     without --legacy-reader: as R2 when either file has fewer reads, and as
#     R1 when R2 is a .gz cut short.
#
# Env:
#   BWA_MEM3            -- the bwa-mem3 binary
#   INPUT_ERR_PHIX_FA   -- the committed test/fixtures/phix.fa
#   INPUT_ERR_WORK_DIR  -- scratch directory (created); each run works in a
#                          new child directory of it, so a rerun starts clean,
#                          removed when the run passes and kept when it fails
#   CC                  -- test-only fault-library compiler (default: cc);
#                          interposition runs on Darwin and Linux
#   python3             -- on PATH: runs the independent watchdog (bounded_run)
set -euo pipefail
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error, so the failure would carry no FAIL: line.
for v in BWA_MEM3 INPUT_ERR_PHIX_FA INPUT_ERR_WORK_DIR; do
    [[ -n ${!v:-} ]] || {
        echo "FAIL: $v must be set" >&2
        exit 1
    }
done
# bounded_run needs python3; without it every watchdog leg would fail with a
# misleading timeout message, so say what is missing up front.
command -v python3 > /dev/null 2>&1 || {
    echo "FAIL: python3 is required on PATH (the independent watchdog)" >&2
    exit 1
}
# A sanitizer build reports a memory error or a leak with exit status 1 by
# default, the status every error leg here expects, so a leg whose stderr
# check also allows lines after its error (mode N or header) could pass on a
# sanitizer report. Give such reports a status no leg expects; the options
# given last win, so this overrides an exitcode already in the environment.
export ASAN_OPTIONS="${ASAN_OPTIONS:+$ASAN_OPTIONS:}exitcode=86"
export LSAN_OPTIONS="${LSAN_OPTIONS:+$LSAN_OPTIONS:}exitcode=86"
# The default hold keys on the host's load-worker cap, which the -v 3 worker
# line names only when BWA3_LOAD_THREADS does not override the count
# (pr_lines reads it), so the override is cleared for every run here.
unset BWA3_LOAD_THREADS
# The pipeline settings whose defaults the legs below assume (the BGZF decode
# workers, the read-ahead depth, streaming, and the batch and cohort-slice
# shapes the slice and -K legs count on) are cleared too; each leg that needs
# one sets it itself. BWA_MEM3_PREREAD_HOLD is kept (pr_lines reads it).
# shellcheck source=test/framework/pipeline_env.sh
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/pipeline_env.sh"
clear_pipeline_env

# Producers this script starts; killed on any exit, including a failure.
producer=
pidfile=
writers=()
# The run directory (W, below) is removed when the script passes, and kept
# when it fails, for debugging.
cleanup() {
    local status=$?
    if [[ -n $producer ]]; then kill "$producer" 2> /dev/null || true; fi
    if [[ ${#writers[@]} -gt 0 ]]; then kill "${writers[@]}" 2> /dev/null || true; fi
    if [[ -n $pidfile && -s $pidfile ]]; then
        local pids=()
        read -ra pids < "$pidfile"
        kill -9 "${pids[@]}" 2> /dev/null || true
    fi
    if [[ $status -eq 0 && -n ${W:-} && -d $W ]]; then
        rm -rf "$W"
    elif [[ -n ${W:-} ]]; then
        echo "kept the run directory for debugging: $W" >&2
    fi
}
trap cleanup EXIT
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
ok() { echo "PASS: $*"; }
# Independent of the aligner's cleanup: a run that hangs (on a FIFO, say) must
# not hang this script before its status and diagnostic assertions can run.
bounded_run() { # <seconds> <command...>
    python3 - "$@" << 'PY'
import subprocess
import sys

try:
    result = subprocess.run(sys.argv[2:], timeout=float(sys.argv[1]), check=False)
except subprocess.TimeoutExpired:
    print("FAIL: command exceeded independent watchdog", file=sys.stderr)
    raise SystemExit(124)
raise SystemExit(result.returncode if result.returncode >= 0 else 128 - result.returncode)
PY
}
mkdir -p "$INPUT_ERR_WORK_DIR" || fail "create work directory"
# A fresh child directory each run: `index` refuses to overwrite an earlier
# run's index files, and nothing the caller keeps in the directory is touched.
W=$(mktemp -d "$INPUT_ERR_WORK_DIR/run.XXXXXX") || fail "create a run directory"
# The reference's file name is unique to the run too: `bwa-mem3 shm` registers
# an index by its basename, and mem attaches any staged index of that name
# (the shm tests stage phix.fa), which would change what the legs below see.
REF="phix-${W##*/}.fa"
# Negative control: prove the watchdog kills a quiet command and preserves
# ordinary failure statuses, before relying on it for any FIFO invocation.
rc=0
bounded_run 0.05 sh -c 'exec sleep 30' > "$W/watchdog.out" 2> "$W/watchdog.err" || rc=$?
if [[ $rc -ne 124 ]] || ! grep -qxF 'FAIL: command exceeded independent watchdog' "$W/watchdog.err"; then
    fail "watchdog negative control did not time out"
fi
rc=0
bounded_run 5 sh -c 'exit 23' > "$W/watchdog.out" 2> "$W/watchdog.err" || rc=$?
[[ $rc -eq 23 ]] || fail "watchdog did not preserve exit 23"
ok "watchdog rejects a stalled command and preserves failure statuses"
cp "$INPUT_ERR_PHIX_FA" "$W/$REF" || fail "copy reference"
"$BWA_MEM3" index "$W/$REF" > /dev/null 2>&1 || fail "index"

# 20 error-free 100 bp reads from phix, one every 200 bases.
awk '!/^>/ { s = s $0 } END {
    q = sprintf("%100s", ""); gsub(/ /, "I", q)
    for (i = 0; i < 20; ++i) printf "@r%d\n%s\n+\n%s\n", i, substr(s, 1 + 200 * i, 100), q
}' "$W/$REF" > "$W/good.fq" || fail "generate reads"
[[ $(wc -l < "$W/good.fq") -eq 80 ]] || fail "generated read count"
# Their mates: the same names, the next 100 bases, so a read paired with the
# wrong mate (or with its mate's role) changes the records.
awk '!/^>/ { s = s $0 } END {
    q = sprintf("%100s", ""); gsub(/ /, "I", q)
    for (i = 0; i < 20; ++i) printf "@r%d\n%s\n+\n%s\n", i, substr(s, 101 + 200 * i, 100), q
}' "$W/$REF" > "$W/mate.fq" || fail "generate mates"
head -n 40 "$W/mate.fq" > "$W/mate_half.fq"
BAD=$'@bad x\nACGTACGTAC\n+\nIII\n' # quality shorter than the sequence
{
    printf '%s' "$BAD"
    cat "$W/good.fq"
} > "$W/bad_first.fq"
{
    cat "$W/good.fq"
    printf '%s' "$BAD"
} > "$W/bad_last.fq"
# Five records with a header comment, then the bad one (record 5).
{
    # awk stops itself: piping to head can kill awk with SIGPIPE, which
    # pipefail turns into a silent exit 141.
    awk 'NR > 20 { exit } NR % 4 == 1 { print $0 " c" (NR - 1) / 4; next } { print }' "$W/good.fq"
    printf '%s' "$BAD"
} > "$W/bad_sixth.fq"
head -n 40 "$W/good.fq" > "$W/half.fq"
: > "$W/empty.fq"
gzip -c "$W/good.fq" > "$W/good.fq.gz"
sz=$(wc -c < "$W/good.fq.gz")
head -c $((sz / 2)) "$W/good.fq.gz" > "$W/trunc.fq.gz"
le16() { # <n> -- n (0..65535) as two little-endian bytes on stdout
    printf '%b' "$(printf '\\0%03o\\0%03o' $(($1 & 255)) $(($1 >> 8)))"
}
# The same reads as BGZF, two blocks and an EOF marker. A BGZF block is a gzip
# member whose header carries the BC subfield with the block size, so it is
# built from gzip's own deflate stream and trailer (gzip -n on stdin writes a
# 10-byte header with no name).
# An optional second argument is more extra-field bytes after BC, as `printf
# %b` escapes; XLEN and BSIZE count them.
bgzf_block() { # <in> [<extra>] -- one BGZF block of <in> (at most 64 KiB) on stdout
    local gz=$W/block.gz len bsize extra=${2-} xlen
    gzip -n -c < "$1" > "$gz" || return 1
    len=$(wc -c < "$gz")
    xlen=$((6 + $(printf '%b' "$extra" | wc -c)))
    bsize=$((len - 10 + 12 + xlen - 1))
    printf '\037\213\010\004\000\000\000\000\000\377'
    le16 "$xlen"
    printf 'BC\002\000'
    le16 "$bsize"
    printf '%b' "$extra"
    tail -c +11 "$gz"
}
head -n 40 "$W/good.fq" > "$W/blk1.fq"
tail -n 40 "$W/good.fq" > "$W/blk2.fq"
{
    bgzf_block "$W/blk1.fq"
    bgzf_block "$W/blk2.fq"
    bgzf_block "$W/empty.fq"
} > "$W/good.bgzf.fq.gz" || fail "write the BGZF fixture"
gzip -dc "$W/good.bgzf.fq.gz" | cmp -s - "$W/good.fq" || fail "the BGZF fixture does not decode to the reads"
{
    bgzf_block "$W/mate.fq"
    bgzf_block "$W/empty.fq"
} > "$W/mate.bgzf.fq.gz" || fail "write the mate BGZF fixture"
gzip -dc "$W/mate.bgzf.fq.gz" | cmp -s - "$W/mate.fq" || fail "the mate BGZF fixture does not decode to the reads"
bsz=$(wc -c < "$W/good.bgzf.fq.gz")
head -c $((bsz / 2)) "$W/good.bgzf.fq.gz" > "$W/trunc.bgzf.fq.gz"

# expect <label> <status> <stderr line> <mode> -- <mem args>
#   mode fatal    -- the line is the last stderr line; SAM header, no records
#   mode last     -- the line is the last stderr line; records not checked
#   mode N        -- the line is anywhere; exactly N alignment records
#   mode header   -- the line is anywhere; SAM header, no records
expect() {
    local label=$1 want_rc=$2 line=$3 mode=$4
    shift 5
    local rc=0
    "$BWA_MEM3" mem "$@" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
    [[ $rc -eq $want_rc ]] || fail "$label: exit status $rc, expected $want_rc"
    grep -qxF -- "$line" "$W/err.txt" || fail "$label: stderr lacks '$line'"
    local nrec
    nrec=$(grep -vc '^@' "$W/out.sam" || true)
    case $mode in
        fatal | last)
            [[ "$(tail -n 1 "$W/err.txt")" == "$line" ]] || fail "$label: '$line' is not the last stderr line"
            ;;
    esac
    case $mode in
        fatal | header)
            grep -q '^@SQ' "$W/out.sam" || fail "$label: no SAM header on stdout"
            [[ $nrec -eq 0 ]] || fail "$label: $nrec alignment records on stdout, expected none"
            ;;
        last) ;;
        *) [[ $nrec -eq $mode ]] || fail "$label: $nrec alignment records on stdout, expected $mode" ;;
    esac
    ok "$label"
}

# in_order <label> <file> <text>... -- each text occurs in the file, the first
# occurrence of each after that of the one before.
in_order() {
    local label=$1 file=$2 prev=0 n
    shift 2
    for t in "$@"; do
        # No pipeline: under pipefail a grep with no match would end the
        # script here, silently, instead of reaching the fail below.
        n=$(awk -v t="$t" 'index($0, t) { print NR; exit }' "$file")
        [[ -n $n ]] || fail "$label: stderr lacks '$t'"
        ((n > prev)) || fail "$label: '$t' (line $n) is not after line $prev"
        prev=$n
    done
    ok "$label"
}

R=$W/$REF
E1='[bseq_read_fast] malformed FASTQ record or read/decode error in the 1st input (record 0)'
E2='[bseq_read_fast] malformed FASTQ record or read/decode error in the 2nd input (record 0)'
E5='[bseq_read_fast] malformed FASTQ record or read/decode error in the 1st input (record 5)'
EL='[bseq_read_orig] malformed FASTQ record or read/decode error in the 1st input (record 0)'
# The shorter file holds 10 reads in most legs below; the others substitute
# the count.
F1='[bseq_read_fast] the 1st file has fewer sequences: it holds 10 (paired files must hold the same number of reads)'
F2='[bseq_read_fast] the 2nd file has fewer sequences: it holds 10 (paired files must hold the same number of reads)'
# The read-ahead's -v 4 line says whether its read waited for the index load:
# "after" when held (BWA_MEM3_PREREAD_HOLD=1, or by default on an x86-64 host
# whose load is capped at 8 workers, which -v 3 reports as "cap 8"), "during"
# otherwise (BWA_MEM3_PREREAD_HOLD=0, arm64, a load capped at 4). The default
# also holds for an index staged in shared memory; the run's reference has a
# basename unique to the run ($REF), so no staged index can match it.
PR_DURING='[0000] first slice read during the index load'
PR_AFTER='[0000] first slice read after the index load'
# pr_lines -- set PR_LINE to the line the run in err.txt must print and
# PR_OTHER to the one it must not.
pr_lines() {
    local hold=0
    case ${BWA_MEM3_PREREAD_HOLD:-} in
        0) hold=0 ;;
        1) hold=1 ;;
        *)
            case $(uname -m) in
                x86_64 | amd64)
                    grep -qF '[M::load_index] index load worker limits:' "$W/err.txt" \
                        || fail "no index load worker limits line to tell the default hold from"
                    if grep -qE '^\[M::load_index\] index load worker limits:.* cap 8\)$' "$W/err.txt"; then
                        hold=1
                    fi
                    ;;
            esac
            ;;
    esac
    if [[ $hold -eq 1 ]]; then
        PR_LINE=$PR_AFTER PR_OTHER=$PR_DURING
    else
        PR_LINE=$PR_DURING PR_OTHER=$PR_AFTER
    fi
}
# engaged <label> <yes|no> <mem args> -- whether the read-ahead ran.
engaged() {
    local label=$1 want=$2
    shift 2
    local rc=0
    "$BWA_MEM3" mem -v 4 "$@" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
    engaged_check "$label" "$want" "$rc"
}
# engaged_check <label> <yes|no> <exit status> -- the checks of engaged() on a
# run already made (out.sam, err.txt).
engaged_check() {
    local label=$1 want=$2 rc=$3
    [[ $rc -eq 0 ]] || fail "$label: exit status $rc"
    pr_lines
    ! grep -qxF -- "$PR_OTHER" "$W/err.txt" || fail "$label: the read-ahead line names the wrong hold mode"
    if grep -qxF -- "$PR_LINE" "$W/err.txt"; then
        [[ $want == yes ]] || fail "$label: the read-ahead ran"
    else
        [[ $want == no ]] || fail "$label: the read-ahead did not run"
    fi
    ok "$label"
}
engaged "read-ahead runs for a local file" yes "$R" "$W/good.fq"
engaged "read-ahead runs for paired local files" yes "$R" "$W/good.fq" "$W/good.fq"
engaged "read-ahead runs for stdin" yes "$R" - < "$W/good.fq"
# Expand paths in the producer, not inside shell source; apostrophes are data.
export INPUT_ERR_GOOD_FQ="$W/good.fq"
# shellcheck disable=SC2016 # The producer shell expands this exported path.
engaged "no read-ahead for a <cmd input" no "$R" '<cat "$INPUT_ERR_GOOD_FQ"'
# shellcheck disable=SC2016 # The producer shell expands this exported path.
engaged "no read-ahead for a <cmd R2" no "$R" "$W/good.fq" '<cat "$INPUT_ERR_GOOD_FQ"'
engaged "no read-ahead under --legacy-reader" no --legacy-reader "$R" "$W/good.fq"
engaged "read-ahead runs for a gzip file" yes "$R" "$W/good.fq.gz"
engaged "read-ahead runs for a BGZF file" yes "$R" "$W/good.bgzf.fq.gz"
grep -qxF '[0000] bgzf_threads: 0 decode workers started' "$W/err.txt" \
    || fail "BGZF file: decode workers started at the default -t"
# The read-ahead thread opens the inputs, so it starts the decode workers too.
BWA_MEM3_BGZF_THREADS=2 engaged "read-ahead runs for a BGZF file with decode workers" yes "$R" "$W/good.bgzf.fq.gz"
grep -qxF '[0000] bgzf_threads: 2 decode workers started' "$W/err.txt" \
    || fail "BGZF file with BWA_MEM3_BGZF_THREADS=2: the decode workers did not start"
# -1 keeps input decoding serial, including an explicit worker override. At
# the same -t and -K, both serial and worker modes must give the plain records.
for end in se pe; do
    plain=("$W/good.fq")
    bgzf=("$W/good.bgzf.fq.gz")
    if [[ $end == pe ]]; then
        plain+=("$W/mate.fq")
        bgzf+=("$W/mate.bgzf.fq.gz")
    fi
    BWA_MEM3_BGZF_THREADS=0 "$BWA_MEM3" mem -t 32 -K 2000 "$R" "${plain[@]}" \
        > "$W/bgzf-$end-plain.out" 2> "$W/bgzf-$end-plain.err" || fail "BGZF $end: plain control failed"
    grep -v '^@PG' "$W/bgzf-$end-plain.out" > "$W/bgzf-$end-plain.sam" || fail "BGZF $end: no plain output"
    records=20
    [[ $end != pe ]] || records=40
    got_records=$(awk '!/^@/ { n++ } END { print n + 0 }' "$W/bgzf-$end-plain.sam")
    [[ $got_records -eq $records ]] || fail "BGZF $end: plain control has $got_records records, expected $records"
    for mode in serial-default serial-override parallel-default parallel-override; do
        opts=()
        worker_env=()
        want=2
        [[ $end != pe ]] || want=1
        case "$mode" in
            serial-*)
                opts=(-1)
                want=0
                ;;
        esac
        case "$mode" in
            *-override)
                worker_env=(BWA_MEM3_BGZF_THREADS=4)
                [[ $mode != parallel-* ]] || want=4
                ;;
        esac
        label="BGZF $end $mode"
        env -u BWA_MEM3_BGZF_THREADS ${worker_env[@]+"${worker_env[@]}"} "$BWA_MEM3" mem \
            -v 4 -t 32 -K 2000 ${opts[@]+"${opts[@]}"} "$R" "${bgzf[@]}" \
            > "$W/bgzf-$end-$mode.out" 2> "$W/bgzf-$end-$mode.err" || fail "$label: mem failed"
        workers="$want"
        [[ $end != pe ]] || workers="$want and $want"
        grep -qxF "[0000] bgzf_threads: $workers decode workers started" "$W/bgzf-$end-$mode.err" \
            || fail "$label: unexpected BGZF worker count (expected $workers)"
        grep -v '^@PG' "$W/bgzf-$end-$mode.out" > "$W/bgzf-$end-$mode.sam" || fail "$label: no output"
        cmp -s "$W/bgzf-$end-plain.sam" "$W/bgzf-$end-$mode.sam" || fail "$label: records differ from plain input"
        ok "$label: $workers workers and plain-input records"
    done
done
# Holding the first-slice read for the load changes only when the slice is
# read, never the output: a paired run gives the same records either way, and
# the -v 4 line shows each mode ran. A bad value is reported and the default
# kept.
for h in 0 1; do
    BWA_MEM3_PREREAD_HOLD=$h "$BWA_MEM3" mem -v 4 "$R" "$W/good.fq" "$W/mate.fq" \
        > "$W/hold$h.sam" 2> "$W/hold$h.err" || fail "BWA_MEM3_PREREAD_HOLD=$h: mem failed"
done
grep -qxF -- "$PR_DURING" "$W/hold0.err" || fail "BWA_MEM3_PREREAD_HOLD=0: the slice was not read during the load"
grep -qxF -- "$PR_AFTER" "$W/hold1.err" || fail "BWA_MEM3_PREREAD_HOLD=1: the slice was not read after the load"
cmp -s "$W/hold0.sam" "$W/hold1.sam" || fail "BWA_MEM3_PREREAD_HOLD: output differs between 0 and 1"
ok "BWA_MEM3_PREREAD_HOLD=0 and =1 give the same output"
BWA_MEM3_PREREAD_HOLD=yes "$BWA_MEM3" mem "$R" "$W/good.fq" > "$W/holdbad.sam" 2> "$W/holdbad.err" \
    || fail "BWA_MEM3_PREREAD_HOLD=yes: mem failed"
grep -qE "^WARNING: BWA_MEM3_PREREAD_HOLD='yes' is not 0 or 1; ignoring it and using [01]\$" "$W/holdbad.err" \
    || fail "BWA_MEM3_PREREAD_HOLD=yes: no warning naming the value and the default kept"
ok "a bad BWA_MEM3_PREREAD_HOLD is reported"

# Process substitution (/dev/fd pipes) and named FIFOs whose writers start
# late are local paths, so the read-ahead opens and reads them while the
# index loads; the records must be the plain files'.
"$BWA_MEM3" mem "$R" "$W/good.fq" "$W/good.fq" > "$W/pair.out" 2> /dev/null || fail "plain pair"
grep -v '^@PG' "$W/pair.out" > "$W/pair.sam" || fail "plain pair: no output"
same_records() { # <label> -- out.sam (minus @PG) is the plain pair's
    grep -v '^@PG' "$W/out.sam" > "$W/got.sam" || fail "$1: no output"
    cmp -s "$W/pair.sam" "$W/got.sam" || fail "$1: records differ from the plain files'"
    ok "$1: records match the plain files'"
}
engaged "read-ahead runs for process substitution" yes "$R" <(cat "$W/good.fq") <(cat "$W/good.fq")
same_records "process substitution"
rm -f "$W/fifo1" "$W/fifo2"
mkfifo "$W/fifo1" "$W/fifo2" || fail "mkfifo"
(
    sleep 2
    cat "$W/good.fq" > "$W/fifo1"
) &
writers+=($!)
(
    sleep 2
    cat "$W/good.fq" > "$W/fifo2"
) &
writers+=($!)
# Reading each FIFO to the end-of-file its writer's close sends is the
# feature here, so bound the run: a run that never finishes (a lost
# end-of-file, say) fails with its stderr instead of hanging the script.
rc=0
bounded_run 60 "$BWA_MEM3" mem -v 4 "$R" "$W/fifo1" "$W/fifo2" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
if [[ $rc -eq 124 ]]; then
    cat "$W/err.txt" >&2
    fail "FIFOs whose writers start late: the run exceeded the 60 s watchdog"
fi
engaged_check "read-ahead runs for FIFOs whose writers start late" yes "$rc"
wait "${writers[@]}" || fail "FIFO writers"
writers=()
same_records "FIFOs whose writers start late"

# A BGZF block followed by a plain gzip member (`cat` of a BGZF file and a gzip
# file) is one valid gzip stream, and so is a BGZF block followed by a member
# whose extra field does not parse as subfields: here BC (with the right
# BSIZE) and then an XP subfield that declares 4 bytes where XLEN leaves 2
# (gzip skips the whole extra field), then the BGZF EOF marker. Neither second
# member is a BGZF block. The fast reader decodes the first block, then hands
# the rest to its gzip decoder; serial, with decode workers (which start), and
# under --legacy-reader (zlib's gzread) the records are the plain files'.
{
    bgzf_block "$W/blk1.fq"
    gzip -n -c < "$W/blk2.fq"
} > "$W/mixed.fq.gz" || fail "write the BGZF-then-gzip fixture"
{
    bgzf_block "$W/blk1.fq"
    bgzf_block "$W/blk2.fq" 'XP\0004\0000\0253\0253'
    bgzf_block "$W/empty.fq"
} > "$W/bad_extra.fq.gz" || fail "write the BGZF-then-malformed-extra-field fixture"
for leg in "mixed.fq.gz:BGZF then gzip" "bad_extra.fq.gz:BGZF then a malformed extra field"; do
    fq=$W/${leg%%:*} label=${leg#*:}
    gzip -dc "$fq" | cmp -s - "$W/good.fq" || fail "the $label fixture does not decode to the reads"
    BWA_MEM3_BGZF_THREADS=0 engaged "read-ahead runs for $label" yes "$R" "$fq" "$fq"
    same_records "$label"
    BWA_MEM3_BGZF_THREADS=2 engaged "read-ahead runs for $label, decode workers" yes "$R" "$fq" "$fq"
    grep -qxF '[0000] bgzf_threads: 2 and 2 decode workers started' "$W/err.txt" \
        || fail "$label: the decode workers did not start"
    same_records "$label, decode workers"
    engaged "no read-ahead for $label under --legacy-reader" no --legacy-reader "$R" "$fq" "$fq"
    same_records "$label, --legacy-reader"
done

expect "malformed first record, SE -t 1" 1 "$E1" fatal -- -t 1 "$R" "$W/bad_first.fq"
expect "malformed first record, SE -t 4" 1 "$E1" fatal -- -t 4 "$R" "$W/bad_first.fq"
expect "malformed record 5 after comments, -C" 1 "$E5" fatal -- -C "$R" "$W/bad_sixth.fq"
expect "malformed first record, PE R1" 1 "$E1" fatal -- "$R" "$W/bad_first.fq" "$W/good.fq"
expect "malformed first record, PE R2" 1 "$E2" fatal -- "$R" "$W/good.fq" "$W/bad_first.fq"
expect "malformed R2 while draining after an empty R1" 1 "$E2" fatal -- "$R" "$W/empty.fq" "$W/bad_first.fq"
expect "malformed first record, stdin" 1 "$E1" fatal -- "$R" - < "$W/bad_first.fq"
# The truncated compressed inputs run at -v 4, so each shows in the same run
# that the read-ahead read it (and, with BWA_MEM3_BGZF_THREADS=2, that the
# decode workers started): the error is held back and replayed, not printed by
# a read on the pipeline.
read_ahead_ran() { # <label> [the -v 4 workers line]
    pr_lines
    grep -qxF -- "$PR_LINE" "$W/err.txt" || fail "$1: the read-ahead did not run"
    [[ -z ${2:-} ]] || grep -qxF -- "$2" "$W/err.txt" || fail "$1: stderr lacks '$2'"
}
expect "truncated gzip input" 1 "$E1" fatal -- -v 4 "$R" "$W/trunc.fq.gz"
read_ahead_ran "truncated gzip input"
# A small .gz whose length trailer (ISIZE) is wrong. The decoder has taken all
# its input by then, so the first buffer fails to decode, and a reader that
# forgot that and read again would find a clean end of input: exit 0, no reads.
{
    head -c $((sz - 1)) "$W/good.fq.gz"
    printf '\377'
} > "$W/isize.fq.gz"
if gzip -t "$W/isize.fq.gz" 2> /dev/null; then fail "the wrong-ISIZE fixture tests clean"; fi
expect "wrong gzip length" 1 "$E1" fatal -- "$R" "$W/isize.fq.gz"
expect "wrong gzip length, stdin" 1 "$E1" fatal -- "$R" - < "$W/isize.fq.gz"
expect "wrong gzip length, -p" 1 "$E1" fatal -- -p "$R" "$W/isize.fq.gz"
expect "wrong gzip length, 2nd file" 1 "$E2" fatal -- "$R" "$W/good.fq" "$W/isize.fq.gz"
legacy_isize() { # <label> <mem args>
    local label="wrong gzip length, --legacy-reader$1" rc=0
    shift
    "$BWA_MEM3" mem --legacy-reader "$@" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
    [[ $rc -eq 1 ]] || fail "$label: exit status $rc, expected 1"
    [[ "$(tail -n 1 "$W/err.txt")" == '[gzread] '*'incorrect length check' ]] \
        || fail "$label: the length error is not the last stderr line"
    ok "$label"
}
legacy_isize "" "$R" "$W/isize.fq.gz"
legacy_isize ", -p" -p "$R" "$W/isize.fq.gz"
legacy_isize ", 2nd file" "$R" "$W/good.fq" "$W/isize.fq.gz"
BWA_MEM3_BGZF_THREADS=0 expect "truncated BGZF input" 1 "$E1" fatal -- -v 4 "$R" "$W/trunc.bgzf.fq.gz"
read_ahead_ran "truncated BGZF input" '[0000] bgzf_threads: 0 decode workers started'
BWA_MEM3_BGZF_THREADS=2 expect "truncated BGZF input, decode workers" 1 "$E1" fatal -- -v 4 "$R" "$W/trunc.bgzf.fq.gz"
read_ahead_ran "truncated BGZF input, decode workers" '[0000] bgzf_threads: 2 decode workers started'
# -K 1000 reads 10 records a batch, so the bad record is read in batch 3. The
# error numbers it from the start of the file (record 20), not of its batch.
expect "malformed record in a later batch (-K)" 1 "${E1/record 0/record 20}" last -- -K 1000 "$R" "$W/bad_last.fq"
# The same in a later batch of pairs while -t 4 workers still align the batch
# before it, with stdout read late, as by a sort downstream: exit 1 on every
# run, with the reader's error, once, whole as the last stderr line, though the
# workers still print theirs (err_fatal_quick holds stderr's lock from the
# message to the exit), and the SAM text on stdout ending on a whole line
# (it holds the output's lock from before its flush). The record number in the
# error counts from the start of its file. An exit() there ran the
# static destructors under the workers, which then locked a destroyed
# dedup-controller mutex: exit 134 (`mutex lock failed`) on 28 of 30 runs on an
# Apple M1 Max, the late reader holding exit() in its output flush. The
# controllers lock while they measure, which takes reads that need extension:
# 8000 pairs of 150 bp with 0.5% substitutions from a random 100 kb reference,
# the quality of R1's record 6800 (from 0) cut short, read in batch 3 of
# -K 1000000. Probabilistic. GCC's C++ library has a no-op mutex destructor, so
# on Linux the old reader exits 1 with its error last, and only a stdout cut
# mid-record (exit() flushed while the write step went on writing) can fail
# it, now and then; hence fewer runs there. The mates leg below does not depend
# on the C++ library.
RND="rnd-${W##*/}.fa"
awk -v ref="$W/$RND" -v o1="$W/rnd_bad.fq" -v o2="$W/rnd_2.fq" -v g1="$W/rnd_1.fq" -v n2="$W/rnd_2n.fq" '
function mut(x,   y, j) {
    y = ""
    for (j = 1; j <= length(x); ++j) y = y (rand() < 0.005 ? b[1 + int(rand() * 4)] : substr(x, j, 1))
    return y
}
BEGIN {
    srand(28); split("A C G T", b, " "); c["A"] = "T"; c["C"] = "G"; c["G"] = "C"; c["T"] = "A"
    for (i = 0; i < 100000; ++i) s = s b[1 + int(rand() * 4)]
    print ">rnd" > ref
    for (i = 0; i < 100000; i += 60) print substr(s, 1 + i, 60) > ref
    q = sprintf("%150s", ""); gsub(/ /, "I", q)
    for (i = 0; i < 8000; ++i) {
        p = int(rand() * 99500); f = 250 + int(rand() * 200)
        m = substr(s, 1 + p + f - 150, 150); r = ""
        for (j = 150; j > 0; --j) r = r c[substr(m, j, 1)]
        a = mut(substr(s, 1 + p, 150)); r = mut(r)
        if (rand() < 0.5) { t = a; a = r; r = t }
        printf "@p%d\n%s\n+\n%s\n", i, a, (i == 6800 ? substr(q, 1, 50) : q) > o1
        printf "@p%d\n%s\n+\n%s\n", i, a, q > g1
        printf "@p%d\n%s\n+\n%s\n", i, r, q > o2
        # The mates leg: R2 names differ from pair 6700 on (batch 3).
        printf "@%s%d\n%s\n+\n%s\n", (i >= 6700 ? "q" : "p"), i, r, q > n2
    }
}' || fail "generate the random reference and pairs"
"$BWA_MEM3" index "$W/$RND" > /dev/null 2>&1 || fail "index the random reference"
# A reader of stdout that starts late, as a sort downstream can.
late_reader() {
    sleep 0.2
    cat > "$W/late_out.sam"
}
# late_batch_runs <label> <runs> <R1> <R2> <error regex> <blank> [mem options],
# or with "--fastq-list <manifest>" for <R1> <R2>:
# each run exits 1 with one line matching the error regex on stderr, as its last
# line (<blank> 1: followed by one blank line, as err_fatal prints a message that
# ends in its own newline), and its stdout, read late, holds the SAM header and
# ends on a whole line: a newline, after a record of at least 11 fields if it
# holds any. It may hold none: with three pipeline workers nothing makes batch 1's
# records wait to be written before batch 3 is read (where the reader legs fail)
# or aligned (where the mates leg does). The pass line counts the runs that held
# records. The later-slice leg below checks, single-end at -t 1, that records
# already written are kept. LATE_LINE is the matched line of the last run.
late_batch_runs() {
    local label=$1 runs=$2 r1=$3 r2=$4 re=$5 blank=$6 i rc line n last with_rec=0
    shift 6
    local args=("$@" "$W/$RND" "$W/$r1" "$W/$r2")
    [[ $r1 != --fastq-list ]] || args=("$@" --fastq-list "$W/$r2" "$W/$RND")
    for ((i = 0; i < runs; ++i)); do
        rc=0
        "$BWA_MEM3" mem -t 4 -K 1000000 "${args[@]}" 2> "$W/err.txt" \
            | late_reader || rc=${PIPESTATUS[0]}
        ((rc == 1)) || fail "$label: run $i exit status $rc, expected 1 ($(tail -n 1 "$W/err.txt"))"
        if ((blank)); then
            [[ -z $(tail -n 1 "$W/err.txt") ]] || fail "$label: run $i: stderr does not end in the error's blank line ($(tail -n 1 "$W/err.txt"))"
            line=$(tail -n 2 "$W/err.txt" | head -n 1)
        else
            line=$(tail -n 1 "$W/err.txt")
        fi
        grep -q -- "$re" <<< "$line" || fail "$label: run $i: the error is not the last stderr line ($line)"
        n=$(grep -c -- "$re" "$W/err.txt" || true)
        ((n == 1)) || fail "$label: run $i: $n error lines, expected 1"
        [[ $(head -c 1 "$W/late_out.sam") == @ ]] || fail "$label: run $i: stdout does not start with the SAM header"
        grep -q '^@SQ' "$W/late_out.sam" || fail "$label: run $i: no SAM header on stdout"
        [[ $(tail -c 1 "$W/late_out.sam" | od -An -tx1 | tr -d ' ') == 0a ]] || fail "$label: run $i: stdout ends inside a line"
        if grep -q -v '^@' "$W/late_out.sam"; then
            with_rec=$((with_rec + 1))
            last=$(tail -n 1 "$W/late_out.sam" | awk -F '\t' '{ print NF }')
            ((last >= 11)) || fail "$label: run $i: stdout's last record has $last fields, not at least 11"
        fi
    done
    LATE_LINE=$line
    ok "$label: $runs runs exit 1, the one error last, stdout on a whole line ($with_rec with records)"
}
# On a Linux host the old code fails the reader legs only now and then (see
# above), so they run fewer times there.
late_runs=20 late_legacy_runs=10 late_names_runs=10
if [[ $(uname -s) != Darwin ]]; then late_runs=5 late_legacy_runs=3 late_names_runs=5; fi
# late_batch_record <label>: LATE_LINE, the reader's error, numbers the bad
# record from the start of the file.
late_batch_record() {
    [[ $LATE_LINE == *"(record 6800)" ]] || fail "$1: the error does not name record 6800: '$LATE_LINE'"
}
late_batch_runs "malformed record in a later paired batch, -t 4, stdout read late" "$late_runs" \
    rnd_bad.fq rnd_2.fq '^\[bseq_read_fast\] malformed FASTQ record or read/decode error in the 1st input (record [0-9]*)$' 0
late_batch_record "malformed record in a later paired batch"
# The same under --legacy-reader: bseq_read_orig also reads a later batch on a
# pipeline thread, and its exit() failed the same way (exit 134 on nearly
# every run on macOS). Fewer runs, as each old run failed nearly every time.
late_batch_runs "malformed record in a later paired batch, -t 4, stdout read late, --legacy-reader" \
    "$late_legacy_runs" rnd_bad.fq rnd_2.fq \
    '^\[bseq_read_orig\] malformed FASTQ record or read/decode error in the 1st input (record [0-9]*)$' 0 \
    --legacy-reader
late_batch_record "malformed record in a later paired batch, --legacy-reader"
# A gzip error at the end of R1 under --legacy-reader: its kseq reads through
# err_gzread, whose exit() ran on the pipeline thread as BSEQ_FATAL's did. The
# 4-byte CRC32 in the gzip trailer is zeroed, so every record decompresses and
# the error is raised at the end of the stream, in the last batch.
gzip -c "$W/rnd_1.fq" > "$W/rnd_crc.fq.gz" || fail "gzip R1"
crc_at=$(($(wc -c < "$W/rnd_crc.fq.gz") - 8))
printf '\0\0\0\0' | dd of="$W/rnd_crc.fq.gz" bs=1 seek="$crc_at" conv=notrunc 2> /dev/null \
    || fail "zero R1's gzip CRC"
if gzip -t "$W/rnd_crc.fq.gz" 2> /dev/null; then fail "R1 with a zeroed CRC still tests clean"; fi
late_batch_runs "gzip CRC error at the end of R1, -t 4, stdout read late, --legacy-reader" \
    "$late_legacy_runs" rnd_crc.fq.gz rnd_2.fq '^\[gzread\] ' 0 --legacy-reader
# Mates with different names from pair 6700 on: the SAM workers find them, in
# several work items at once, while the read step and the write step run. With
# err_fatal's exit() each worker printed its message and exited: on macOS every
# run printed more than one, and nearly every run cut stdout mid-record. Their
# cause, several threads inside exit() at once, does not depend on the C++
# library.
late_batch_runs "mates with different names in a later paired batch, -t 4, stdout read late" \
    "$late_names_runs" rnd_1.fq rnd_2n.fq \
    '^\[mem_pe_emit\] paired reads have different names: "p[0-9]*", "q[0-9]*"$' 1
# The rows of a --fastq-list (#1025): the read step opens, reads and closes a row
# while the workers align the row before it, so its errors take the same exit,
# and name the row. In the second row: a malformed record (its 10th from 0)
# under each reader, mates with different names, and, with a third row after it,
# a .gz cut in its trailer, which --legacy-reader learns of when it closes the
# file.
tail -n +27161 "$W/rnd_bad.fq" > "$W/row_bad.fq"
tail -n +27161 "$W/rnd_2.fq" > "$W/row_2.fq"
tail -n +26761 "$W/rnd_1.fq" > "$W/row_names_1.fq"
tail -n +26761 "$W/rnd_2n.fq" > "$W/row_names_2.fq"
gzip -c "$W/rnd_1.fq" | head -c "$crc_at" > "$W/row_cut.fq.gz"
late_list() { # late_list <manifest> <row>...
    local out="$W/$1"
    shift
    printf '%s\n' RGID,Read1File,Read2File "$@" > "$out"
}
late_list row_bad.csv "a,$W/rnd_1.fq,$W/rnd_2.fq" "b,$W/row_bad.fq,$W/row_2.fq"
late_list row_names.csv "a,$W/rnd_1.fq,$W/rnd_2.fq" "b,$W/row_names_1.fq,$W/row_names_2.fq"
late_list row_cut.csv "a,$W/rnd_1.fq,$W/rnd_2.fq" "b,$W/row_cut.fq.gz," "c,$W/row_2.fq,"
late_batch_runs "malformed record in a later --fastq-list row" "$late_runs" --fastq-list row_bad.csv \
    '^\[bseq_read_fast\] .*/row_bad.csv:3: malformed FASTQ record or read/decode error in the 1st input (record 10)$' 0
late_batch_runs "malformed record in a later --fastq-list row, --legacy-reader" "$late_legacy_runs" \
    --fastq-list row_bad.csv \
    '^\[bseq_read_orig\] .*/row_bad.csv:3: malformed FASTQ record or read/decode error in the 1st input (record 10)$' 0 \
    --legacy-reader
late_batch_runs "a cut .gz in a later --fastq-list row, --legacy-reader" "$late_legacy_runs" \
    --fastq-list row_cut.csv '^\[gzclose\] .*/row_cut.csv:3: ' 0 --legacy-reader
late_batch_runs "mates with different names in a later --fastq-list row" "$late_names_runs" \
    --fastq-list row_names.csv \
    '^\[mem_pe_emit\] .*/row_names.csv:3: paired reads have different names: "p[0-9]*", "q[0-9]*"$' 1
# A malformed record in a later slice of the first batch, single-end: each
# slice is aligned and written as a batch of its own, so the slices before the
# bad record are already in the output when mem exits 1. At -t 1 the write of a
# slice ends before the next slice is read, so the prefix is exact: the reads
# of every slice read (-v 4 "read_chunk: ..., nseq: N"), in input order. The
# reader numbers the bad record from the start of the file, not of its slice.
label="malformed record in a later single-end slice"
rc=0
BWA_MEM3_COHORT_SLICE_ALL=1 "$BWA_MEM3" mem -v 4 -t 1 -K 8000 "$R" "$W/bad_last.fq" \
    > "$W/out.sam" 2> "$W/err.txt" || rc=$?
((rc == 1)) || fail "$label: exit status $rc, expected 1"
n_sliced=$(awk '/^\[0000\] read_chunk: .*, slice: / {
    for (i = 1; i < NF; ++i) if ($i == "nseq:") n += $(i + 1)
} END { print n + 0 }' "$W/err.txt")
((n_sliced > 0)) || fail "$label: no slice was read before it"
n_good=$(($(wc -l < "$W/good.fq") / 4))
((n_sliced < n_good)) || fail "$label: $n_sliced reads sliced, but only $n_good precede the bad record"
E_SLICE="[bseq_read_fast] malformed FASTQ record or read/decode error in the 1st input (record $n_good)"
[[ "$(tail -n 1 "$W/err.txt")" == "$E_SLICE" ]] || fail "$label: '$E_SLICE' is not the last stderr line"
grep -q '^@SQ' "$W/out.sam" || fail "$label: no SAM header on stdout"
names=$(awk '!/^@/ { printf "%s ", $1 }' "$W/out.sam")
want=$(awk -v n="$n_sliced" 'BEGIN { for (i = 0; i < n; ++i) printf "r%d ", i }')
[[ $names == "$want" ]] || fail "$label: records '$names', expected the $n_sliced reads before it ('$want')"
ok "$label: the $n_sliced reads of the slices before it are written"
expect "malformed first record, --legacy-reader" 1 "$EL" fatal -- --legacy-reader "$R" "$W/bad_first.fq"
# A FASTQ cut off at end of input inside a record's header or sequence line
# (#874): after a record with a '+' line, an '@' record that ends before its
# own '+' line is malformed, not a record with no quality. Cut inside the
# sequence, at the end of its line, after the header line, inside the header,
# and at the '@'. -K 1000 reads 10 records a batch (5 pairs), so the cut
# record, after 20 good ones in its file, is read in batch 3 (batch 5 in a
# pair, or that call's drain of the 2nd file). Both readers number it from the
# start of its own file: record 20.
CUT1=${E1/record 0/record 20}
CUT2=${E2/record 0/record 20}
head -n 4 "$W/mate.fq" | sed 's/^@r0$/@r20/' > "$W/extra.fq"
cat "$W/good.fq" "$W/extra.fq" > "$W/good21.fq"
i=0
for cut in '@cut x\nACGTACGTAC' '@cut x\nACGTACGTAC\n' '@cut x\n' '@cu' '@'; do
    i=$((i + 1))
    {
        cat "$W/good.fq"
        printf '%b' "$cut"
    } > "$W/cut$i.fq"
    {
        cat "$W/mate.fq"
        printf '%b' "$cut"
    } > "$W/cutm$i.fq"
    label="FASTQ cut before its '+' line ($cut)"
    for reader in "" --legacy-reader; do
        e1=$CUT1 e2=$CUT2
        [[ -z $reader ]] || e1=${CUT1/_fast/_orig} e2=${CUT2/_fast/_orig}
        expect "$label, SE${reader:+, $reader}" 1 "$e1" last -- ${reader:+"$reader"} -K 1000 "$R" "$W/cut$i.fq"
        expect "$label, PE R2${reader:+, $reader}" 1 "$e2" last -- \
            ${reader:+"$reader"} -K 1000 "$R" "$W/good21.fq" "$W/cutm$i.fq"
        expect "$label, PE R2 drained${reader:+, $reader}" 1 "$e2" last -- \
            ${reader:+"$reader"} -K 1000 "$R" "$W/good.fq" "$W/cutm$i.fq"
    done
done
# -p (interleaved pairs in one file), cut inside the sequence and at the '@',
# and gzip, cut inside the sequence.
# The first 10 reads, each followed by its mate: 20 records, 2 batches.
awk 'NR == FNR { m[FNR] = $0; next }
    FNR <= 40 { print; if (FNR % 4 == 0) for (j = FNR - 3; j <= FNR; ++j) print m[j] }' \
    "$W/mate.fq" "$W/good.fq" > "$W/good_p.fq"
{
    cat "$W/good_p.fq"
    printf '@cut\nACGTACGTAC'
} > "$W/cut_p.fq"
{
    cat "$W/good_p.fq"
    printf '@'
} > "$W/cut_p_at.fq"
gzip -c "$W/cut1.fq" > "$W/cut1.fq.gz"
for reader in "" --legacy-reader; do
    e1=$CUT1
    [[ -z $reader ]] || e1=${CUT1/_fast/_orig}
    expect "FASTQ cut before its '+' line, -p${reader:+, $reader}" 1 "$e1" last -- \
        ${reader:+"$reader"} -p -K 1000 "$R" "$W/cut_p.fq"
    expect "FASTQ cut before its '+' line (@), -p${reader:+, $reader}" 1 "$e1" last -- \
        ${reader:+"$reader"} -p -K 1000 "$R" "$W/cut_p_at.fq"
    expect "FASTQ cut before its '+' line, gzip${reader:+, $reader}" 1 "$e1" last -- \
        ${reader:+"$reader"} -K 1000 "$R" "$W/cut1.fq.gz"
done
# Not cuts, read as before by both readers: '@'-headed FASTA (no '+' line
# anywhere) with and without a final newline, a FASTQ whose only record is cut
# (which cannot be told from it), and a FASTQ and a FASTA whose last line has
# no newline.
awk 'NR % 4 == 1 || NR % 4 == 2' "$W/good.fq" > "$W/at_fasta.fq"
printf '%s' "$(cat "$W/at_fasta.fq")" > "$W/at_fasta_nonl.fq"
printf '%s' "$(cat "$W/good.fq")" > "$W/good_nonl.fq"
printf '%s' "$(awk 'NR % 4 == 1 { print ">" substr($0, 2) } NR % 4 == 2' "$W/good.fq")" > "$W/good_nonl.fa"
gzip -c "$W/at_fasta.fq" > "$W/at_fasta.fq.gz"
head -n 2 "$W/good.fq" > "$W/one_cut.fq"
READ20=$'\t[0000][ M::kt_pipeline] read 20 sequences (2000 bp)...'
for f in at_fasta.fq at_fasta_nonl.fq at_fasta.fq.gz good_nonl.fq good_nonl.fa; do
    for reader in "" --legacy-reader; do
        expect "$f, accepted${reader:+, $reader}" 0 "$READ20" 20 -- ${reader:+"$reader"} "$R" "$W/$f"
    done
done
for reader in "" --legacy-reader; do
    expect "a FASTQ whose only record is cut, accepted${reader:+, $reader}" 0 \
        $'\t[0000][ M::kt_pipeline] read 1 sequences (100 bp)...' 1 -- ${reader:+"$reader"} "$R" "$W/one_cut.fq"
done
# R2 exists but cannot be opened: the read-ahead's failed second open, after
# the first has succeeded, is reported after the load (as root it is readable).
if [[ "$(id -u)" -ne 0 ]]; then
    cp "$W/good.fq" "$W/unreadable.fq"
    chmod 000 "$W/unreadable.fq"
    expect "unreadable R2" 1 "[E::main_mem] failed to open file \`$W/unreadable.fq'." last -- \
        "$R" "$W/good.fq" "$W/unreadable.fq"
    chmod 600 "$W/unreadable.fq"
else
    echo "SKIP: unreadable R2 (running as root)"
fi
# --alt-project error after the index load: the phix index under a prefix
# whose .alt names only a contig the index lacks. --alt-project does not
# change whether the read-ahead runs (a local file, as in the first engaged
# leg). The hold is pinned off, so the first slice is read during the load
# and the error return must free it: with the hold on, the read would be
# released unread. Every unfinished helper gets one monotonic one-second
# cleanup budget. This small local fixture is expected to finish within it;
# the -v 4 drop-line assertion below proves normal join-and-free teardown ran,
# not an _exit, which would skip LeakSanitizer and let a missing drop pass.
# Link targets are relative to the link's own directory (both are in $W), so
# the links resolve when INPUT_ERR_WORK_DIR is a relative path too.
for f in "$W/$REF".*; do
    ln -sf "${f##*/}" "$W/alt$REF${f#"$W/$REF"}" || fail "link the index for the .alt leg"
done
printf 'chrNotThere\t0\tphix\t1\t60\t10M\t*\t0\t0\t*\t*\n' > "$W/alt$REF.alt"
ALT_ERR="[E::main_mem] --alt-project: no ALT contig in $W/alt$REF.alt has a usable alignment (see any [W::alt_lift_load] warnings above for the lines it skipped)"
BWA_MEM3_PREREAD_HOLD=0 expect "--alt-project with no usable ALT, after the read-ahead" 1 "$ALT_ERR" \
    0 -- -v 4 --alt-project keep-alt "$W/alt$REF" "$W/good.fq"
in_order "--alt-project with no usable ALT: the read slice is dropped after the error" "$W/err.txt" \
    "$ALT_ERR" "[0000] first slice dropped after its read"
# Hold the prefetch inside its 18-byte sniff, replace its FIFO pathname with
# a regular file, then let BED validation fail. The BED is a FIFO whose open
# orders validation after the replacement: the loader's open returns only once
# the writer has opened it, after the replacement. The writer then sends an
# invalid first line and keeps writing until the loader stops reading, so the
# loader's buffered reads fill and it fails on line 1 with no end-of-file.
# Opening the writer proves the prefetch owns the old FIFO. Cleanup must not
# trust stat() enough to wait forever for that open.
rm -f "$W/open.fifo" "$W/open.saved" "$W/exclude.fifo"
mkfifo "$W/open.fifo" "$W/exclude.fifo" || fail "create unfinished-open FIFOs"
(
    exec 7> "$W/open.fifo"
    mv "$W/open.fifo" "$W/open.saved" || exit 1
    cp "$W/good.fq" "$W/open.fifo" || exit 1
    # Ends with SIGPIPE once the loader closes the BED; fd 7 stays open.
    {
        printf 'invalid\n'
        yes
    } > "$W/exclude.fifo" 2> /dev/null || true
    exec sleep 8
) &
producer=$!
SECONDS=0
rc=0
BWA_MEM3_PREREAD_HOLD=0 bounded_run 15 "$BWA_MEM3" mem --alt-project keep-alt \
    --alt-project-exclude-bed "$W/exclude.fifo" "$W/alt$REF" "$W/open.fifo" \
    > "$W/open.sam" 2> "$W/open.err" || rc=$?
elapsed=$SECONDS
kill "$producer" 2> /dev/null || true
wait "$producer" 2> /dev/null || true
producer=
[[ $rc -ne 124 ]] || fail "unfinished open: independent watchdog timed out"
[[ $rc -eq 1 ]] || fail "unfinished open: exit status $rc, expected 1"
[[ -f $W/open.fifo && -p $W/open.saved ]] || fail "unfinished open: FIFO was not replaced"
grep -qxF -- "[E::main_mem] --alt-project-exclude-bed: $W/exclude.fifo line 1: expected tab-delimited CHROM, start, end" \
    "$W/open.err" || fail "unfinished open: BED validation did not fail"
[[ ! -s $W/open.sam ]] || fail "unfinished open: unexpected output"
# Leave startup headroom, but a run that waits for the 8-second writer fails.
((elapsed < 7)) || fail "unfinished open: waited ${elapsed}s for the FIFO writer"
ok "unfinished input open is bounded after a pathname replacement"

# Interpose only this process's input read/metadata/clock, never a real mount
# or the host clock. The interposer holds every read of the BED, a regular
# file named by INPUT_ERR_FAULT_GATE, until the input's read has written the
# marker and entered its stall (at most 10 s, then exit 88), so BED validation
# fails during the stall and each case reaches an unfinished open and a
# published regular fd. The interposer writes <marker>.gated when it lets a
# held BED read through; each case requires it, so a gate that never engaged
# fails the case instead of passing on timing.
fault_src="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/preread_cleanup_faults.c"
case "$(uname -s)" in
    Darwin)
        fault_flags=(-dynamiclib)
        fault_lib="$W/cleanup-faults.dylib"
        fault_env=("DYLD_INSERT_LIBRARIES=$fault_lib")
        ;;
    Linux)
        fault_flags=(-shared -fPIC)
        fault_lib="$W/cleanup-faults.so"
        # LD_PRELOAD splits on whitespace; the search path preserves spaces.
        fault_env=("LD_PRELOAD=cleanup-faults.so" "LD_LIBRARY_PATH=$W${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}")
        ;;
    *)
        fault_env=()
        echo "SKIP: cleanup fault interposition requires Darwin or Linux"
        ;;
esac
if [[ ${#fault_env[@]} -gt 0 ]]; then
    if ! "${CC:-cc}" -std=gnu11 -Wall -Wextra "$fault_src" "${fault_flags[@]}" -o "$fault_lib" \
        > "$W/fault-compile.log" 2>&1; then
        cat "$W/fault-compile.log" >&2
        fail "compile cleanup fault interposer"
    fi
    cp "$W/good.fq" "$W/stall.fq" || fail "copy stalled read fixture"
    # fault_case <fault> <name> [<gate file>] -- run the stalled-read case
    # with fault <fault>, its work files named $W/<name>.*, and the gate on
    # <gate file> (default: the case's own BED). Sets the globals marker and
    # bed (paths), sam and err (its stdout and stderr files), rc and elapsed
    # (the run's exit status and seconds), bed_diag (1 when stderr has the BED
    # diagnostic) and fault_ok (1 when the case passes, gate evidence
    # included).
    fault_case() {
        local fault=$1 name=$2
        marker="$W/$name.marker" bed="$W/$name.bed" sam="$W/$name.sam" err="$W/$name.err"
        local gate=${3:-$bed}
        # A work directory reused from a run that made $bed a FIFO would block
        # the write below; remove it first.
        rm -f "$marker" "$marker.gated" "$marker.hooked" "$bed"
        printf 'invalid\n' > "$bed" || fail "write stalled-read BED"
        SECONDS=0
        rc=0
        INPUT_ERR_FAULT_INPUT="$W/stall.fq" INPUT_ERR_FAULT_MARKER="$marker" INPUT_ERR_FAULT_GATE="$gate" \
            INPUT_ERR_FAULT="$fault" BWA_MEM3_PREREAD_HOLD=0 bounded_run 15 env "${fault_env[@]}" \
            "$BWA_MEM3" mem --alt-project keep-alt --alt-project-exclude-bed "$bed" \
            "$W/alt$REF" "$W/stall.fq" > "$sam" 2> "$err" || rc=$?
        elapsed=$SECONDS
        bed_diag=0
        grep -qxF "[E::main_mem] --alt-project-exclude-bed: $bed line 1: expected tab-delimited CHROM, start, end" \
            "$err" && bed_diag=1
        fault_ok=0
        if [[ $rc -eq 1 && -s $marker && -s $marker.gated && ! -s $sam && $bed_diag -eq 1 ]] && ((elapsed < 7)); then
            fault_ok=1
        fi
    }
    fault_failed=0
    for fault in stat clock "done"; do
        fault_case "$fault" "stall-$fault"
        # The interposer writes <marker>.hooked once its stat is called at
        # all. Without it this libc's programs call no stat symbol it can
        # replace (glibc before 2.33 calls __xstat), so the stat stall cannot
        # engage: report that rather than judge the case.
        if [[ $fault == stat && ! -e $marker.hooked ]]; then
            echo "SKIP: cleanup stat fault: this libc's stat cannot be interposed (glibc before 2.33)"
            continue
        fi
        if ((fault_ok)); then
            ok "cleanup $fault fault: bounded fatal exit after injected reader stall, BED read gated"
        else
            echo "FAIL: cleanup $fault fault: exit=$rc elapsed=${elapsed}s (expected exit 1 before 7s, no output, injected stall, gated BED read and BED diagnostic; 88 means the gated BED read never saw the stall)" >&2
            cat "$err" >&2
            fault_failed=1
        fi
    done
    [[ $fault_failed -eq 0 ]] || fail "bounded cleanup fault cases"
    # Negative control: a gate keyed to a file the run never reads leaves the
    # BED ungated. The run still fails on the BED as usual, but no
    # <marker>.gated is written, so the evidence check above would fail it.
    # (Whether the stall marker is written first is a race here, so it is not
    # checked.)
    : > "$W/stall-control.decoy"
    fault_case "done" "stall-control" "$W/stall-control.decoy"
    if [[ $rc -ne 1 || -s $sam || $bed_diag -ne 1 || -e $marker.gated ]]; then
        cat "$err" >&2
        fail "cleanup fault control: exit=$rc (expected exit 1, no output, the BED diagnostic and no gate evidence for a gate on an unread file)"
    fi
    ok "cleanup fault control: a mis-keyed gate leaves no gate evidence"
    # Starting BGZF decode workers queries the input's metadata (fstat),
    # which can stall on a network mount. The read-ahead publishes the open
    # before that, so an output that cannot be opened is still reported at
    # once. fstat_case stalls that fstat for 8 seconds (the interposer's
    # fstat fault) in a run of <mem args> on the BGZF reads with two decode
    # workers a file, writing $W/<name>.{err,marker}; it sets rc and elapsed,
    # and returns 1 (after a SKIP: line) when this libc's programs call no
    # fstat symbol the interposer can replace (glibc before 2.33), as the
    # interposer's <marker>.hooked shows.
    fstat_case() {
        local name=$1
        shift
        rm -f "$W/$name.marker" "$W/$name.marker.hooked"
        SECONDS=0
        rc=0
        INPUT_ERR_FAULT_INPUT="$W/good.bgzf.fq.gz" INPUT_ERR_FAULT_MARKER="$W/$name.marker" \
            INPUT_ERR_FAULT=fstat BWA_MEM3_BGZF_THREADS=2 bounded_run 20 env "${fault_env[@]}" \
            "$BWA_MEM3" mem "$@" "$R" "$W/good.bgzf.fq.gz" > /dev/null 2> "$W/$name.err" || rc=$?
        elapsed=$SECONDS
        if [[ ! -e $W/$name.marker.hooked ]]; then
            echo "SKIP: $name: this libc's fstat cannot be interposed (glibc before 2.33)"
            return 1
        fi
    }
    # The -o error, exit 1, well before the stall ends, after the stall began.
    if fstat_case fstat-o -o "$W/no/such/dir/fstat.sam"; then
        if [[ $rc -ne 1 || ! -s $W/fstat-o.marker ]] || ((elapsed >= 6)) \
            || ! grep -qxF "Error: can't open $W/no/such/dir/fstat.sam output file" "$W/fstat-o.err"; then
            cat "$W/fstat-o.err" >&2
            fail "stalled worker set-up: exit=$rc elapsed=${elapsed}s (expected exit 1 with the -o error before 6s, and the fstat stall marker)"
        fi
        ok "a stalled BGZF worker set-up does not delay the -o open error"
    fi
    # With an output that opens, at -v 4: the run waits for the stalled
    # set-up before its workers line (which then reports the two workers it
    # started, not the zero it would read before the set-up), that line comes
    # after the output is open (after the held settings warning, which is
    # printed there), and the records are those of a run without the stall.
    BWA_MEM3_BGZF_THREADS=2 "$BWA_MEM3" mem "$R" "$W/good.bgzf.fq.gz" 2> /dev/null \
        | grep -v '^@PG' > "$W/fstat-ref.sam" || fail "stalled worker set-up: reference run"
    if BWA_MEM3_COHORT_SLICES=zz fstat_case fstat-v4 -v 4 -o "$W/fstat-v4.sam"; then
        if [[ $rc -ne 0 || ! -s $W/fstat-v4.marker ]] || ((elapsed < 8)); then
            cat "$W/fstat-v4.err" >&2
            fail "stalled worker set-up, -v 4: exit=$rc elapsed=${elapsed}s (expected exit 0 after the 8-second stall, and the fstat stall marker)"
        fi
        in_order "stalled worker set-up, -v 4: the workers line waits for the set-up, after the output opens" \
            "$W/fstat-v4.err" \
            "WARNING: BWA_MEM3_COHORT_SLICES='zz' is not an integer in 0..20; ignoring it and using 6" \
            '[0000] bgzf_threads: 2 decode workers started'
        grep -v '^@PG' "$W/fstat-v4.sam" | cmp -s - "$W/fstat-ref.sam" \
            || fail "stalled worker set-up, -v 4: records differ from the run without the stall"
        ok "stalled worker set-up, -v 4: records match the run without the stall"
    fi
fi
expect "2nd file has fewer reads" 1 "$F2" fatal -- "$R" "$W/good.fq" "$W/mate_half.fq"
expect "1st file has fewer reads" 1 "$F1" fatal -- "$R" "$W/half.fq" "$W/mate.fq"
expect "2nd file has fewer reads, --legacy-reader" 1 "${F2/fast/orig}" fatal -- \
    --legacy-reader "$R" "$W/good.fq" "$W/mate_half.fq"
expect "1st file has fewer reads, --legacy-reader" 1 "${F1/fast/orig}" fatal -- \
    --legacy-reader "$R" "$W/half.fq" "$W/mate.fq"
# -K 2000 is 10 pairs a batch: the shorter file ends with the 1st batch, and
# the next read fails. At -t 1 that batch is written before the next read, so
# its 20 records are in the output, the same records (pairing included) as
# from two files of 10 reads each.
"$BWA_MEM3" mem -t 1 -K 2000 "$R" "$W/half.fq" "$W/mate_half.fq" 2> /dev/null | grep -v '^@PG' > "$W/kbatch.sam" \
    || fail "-K batch boundary: the run on 10 pairs failed"
k_boundary() { # <label> <error line> <R1> <R2>
    expect "$1" 1 "$2" 20 -- -t 1 -K 2000 "$R" "$3" "$4"
    [[ "$(tail -n 1 "$W/err.txt")" == "$2" ]] || fail "$1: '$2' is not the last stderr line"
    grep -v '^@PG' "$W/out.sam" | cmp -s - "$W/kbatch.sam" || fail "$1: records differ from the run on 10 pairs"
    ok "$1: error last, the 1st batch's records as from 10 pairs"
}
k_boundary "2nd file ends at a -K batch boundary" "$F2" "$W/good.fq" "$W/mate_half.fq"
k_boundary "1st file ends at a -K batch boundary" "$F1" "$W/half.fq" "$W/mate.fq"
# --legacy-reader with a .gz mate cut short: zlib's gzread reports the cut as
# end of file, so without a check the cut mate reads as the shorter file. The
# record number is where the cut falls, so it is matched, not pinned.
gzip -c "$W/mate.fq" > "$W/mate.fq.gz"
msz=$(wc -c < "$W/mate.fq.gz")
head -c $((msz / 2)) "$W/mate.fq.gz" > "$W/trunc_mate.fq.gz"
legacy_cut() { # <label> <1st|2nd> <R1> <R2>
    local label=$1 which=$2 rc=0 last
    local re="^\[bseq_read_orig\] malformed FASTQ record or read/decode error in the $which input \(record [0-9]+\)\$"
    shift 2
    "$BWA_MEM3" mem --legacy-reader "$R" "$@" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
    ((rc == 1)) || fail "$label: exit status $rc, expected 1"
    last=$(tail -n 1 "$W/err.txt")
    [[ $last =~ $re ]] || fail "$label: the last stderr line is '$last', expected the $which input's decode error"
    ok "$label"
}
legacy_cut "--legacy-reader, cut .gz 1st file, intact 2nd" 1st "$W/trunc.fq.gz" "$W/mate.fq"
legacy_cut "--legacy-reader, intact 1st file, cut .gz 2nd" 2nd "$W/good.fq" "$W/trunc_mate.fq.gz"
expect "-p ignores a second file" 0 "[W::main_mem] when '-p' is in use, the second query file is ignored." 20 -- \
    -p "$R" "$W/good.fq" "$W/good.fq"

expect "empty 1st file" 1 "${F1/holds 10/holds 0}" fatal -- -t 1 "$R" "$W/empty.fq" "$W/good.fq"
in_order "empty 1st file: error where the first read prints it" "$W/err.txt" \
    '* Done reading Index!!' '* Threads used (compute): 1' "${F1/holds 10/holds 0}"

rc=0
BWA_MEM3_COHORT_SLICES=zz "$BWA_MEM3" mem -t 1 "$R" "$W/good.fq" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
[[ $rc -eq 0 ]] || fail "held lines: exit status $rc"
in_order "held lines print where they did" "$W/err.txt" \
    '* Done reading Index!!' \
    "WARNING: BWA_MEM3_COHORT_SLICES='zz' is not an integer in 0..20; ignoring it and using 6" \
    '* Threads used (compute): 1' \
    '[0000] read_chunk: ' \
    $'\t[0000][ M::kt_pipeline] read 20 sequences (2000 bp)...'

# SAM, BAM and CRAM as read input (#1045): the FASTQ parsers would read a few
# junk records from one and exit 0. Each is refused by both readers, as any
# input, with the file named. The BAM is mem's own (so no samtools is needed)
# and the CRAM is the start of one, which is all the check reads.
"$BWA_MEM3" mem "$R" "$W/good.fq" > "$W/aln.sam" 2> /dev/null || fail "make the SAM input"
"$BWA_MEM3" mem --bam=1 "$R" "$W/good.fq" > "$W/aln.bam" 2> /dev/null || fail "make the BAM input"
grep -v '^@' "$W/aln.sam" > "$W/nohdr.sam" || fail "make the SAM input with no header"
{
    printf 'CRAM\003\000'
    head -c 2000 /dev/zero
} > "$W/aln.cram"
gzip -c "$W/aln.sam" > "$W/aln.sam.gz"
# A header and no reads, in one line; and alignment lines longer than either
# reader's first buffer (16 KiB with --legacy-reader, 1 MiB without), so cut in
# SEQ with no header, and in CIGAR after one header line.
printf '@HD\tVN:1.6\n' > "$W/hdr.sam"
awk 'BEGIN {
    for (s = "ACGTACGTACGTACGT"; length(s) < 1200000; ) s = s s
    printf "r1\t4\t*\t0\t0\t*\t*\t0\t0\t%s\t*\n", s
}' > "$W/longseq.sam"
awk 'BEGIN {
    for (s = "10M1I10M1D"; length(s) < 1200000; ) s = s s
    printf "@PG\tID:x\nr1\t0\tc\t1\t60\t%s\t*\t0\t0\tACGT\tIIII\n", s
}' > "$W/longcigar.sam"
long=$W/$(printf 'd%.0s' {1..200})/$(printf 'e%.0s' {1..200})
mkdir -p "$long" || fail "make the long path"
cp "$W/aln.bam" "$long/aln.bam" || fail "copy the BAM to the long path"
refused() { # <file name in the error> <BAM|CRAM|SAM> -- the error line
    local ext
    ext=$(tr '[:upper:]' '[:lower:]' <<< "$2")
    printf '%s' "[mem_check_inputs] input \`$1' is $2, not FASTQ or FASTA. Convert it with samtools:" \
        " \`samtools fastq in.$ext | bwa-mem3 mem [your options] -p ref.fa -' for paired reads" \
        " (run \`samtools collate' first if mates are not adjacent), without -p for single-end reads"
}
for rd in fast orig; do
    flag=()
    [[ $rd == orig ]] && flag=(--legacy-reader)
    for in in aln.bam:BAM aln.cram:CRAM aln.sam:SAM nohdr.sam:SAM aln.sam.gz:SAM \
        hdr.sam:SAM longseq.sam:SAM longcigar.sam:SAM; do
        fn=$W/${in%:*} fmt=${in#*:}
        expect "${in%:*} refused ($rd)" 1 "$(refused "$fn" "$fmt")" fatal -- ${flag[@]+"${flag[@]}"} "$R" "$fn"
        expect "${in%:*} refused on stdin ($rd)" 1 "$(refused - "$fmt")" fatal -- \
            ${flag[@]+"${flag[@]}"} "$R" - < "$fn"
        expect "${in%:*} refused as the 2nd file ($rd)" 1 "$(refused "$fn" "$fmt")" fatal -- \
            ${flag[@]+"${flag[@]}"} "$R" "$W/good.fq" "$fn"
        expect "${in%:*} refused with -p ($rd)" 1 "$(refused "$fn" "$fmt")" fatal -- \
            ${flag[@]+"${flag[@]}"} -p "$R" "$fn"
    done
    # A long path is printed whole (the read-ahead holds the message).
    expect "BAM under a long path refused ($rd)" 1 "$(refused "$long/aln.bam" BAM)" fatal -- \
        ${flag[@]+"${flag[@]}"} "$R" "$long/aln.bam"
    # One message and exit 1 every time, with four workers.
    for ((i = 0; i < 10; ++i)); do
        rc=0
        "$BWA_MEM3" mem -t 4 ${flag[@]+"${flag[@]}"} "$R" "$W/good.fq" "$W/aln.bam" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
        [[ $rc -eq 1 ]] || fail "BAM as the 2nd file, -t 4 ($rd), run $i: exit status $rc, expected 1"
        [[ $(grep -cF '[mem_check_inputs]' "$W/err.txt") -eq 1 && "$(tail -n 1 "$W/err.txt")" == "$(refused "$W/aln.bam" BAM)" ]] \
            || fail "BAM as the 2nd file, -t 4 ($rd), run $i: not one error, last on stderr"
    done
    ok "BAM as the 2nd file, -t 4 ($rd): exit 1 and one message on 10 runs"
    # Accepted, with the records of the plain file: gzip, BGZF, and stdin from
    # a pipe (the bytes looked at must reach the parser).
    "$BWA_MEM3" mem ${flag[@]+"${flag[@]}"} "$R" "$W/good.fq" 2> /dev/null | grep -v '^@PG' > "$W/plain.sam" \
        || fail "plain FASTQ ($rd)"
    for fn in good.fq.gz good.bgzf.fq.gz pipe; do
        rc=0
        if [[ $fn == pipe ]]; then
            cat "$W/good.fq" | "$BWA_MEM3" mem ${flag[@]+"${flag[@]}"} "$R" - > "$W/out.sam" 2> "$W/err.txt" || rc=$?
        else
            "$BWA_MEM3" mem ${flag[@]+"${flag[@]}"} "$R" "$W/$fn" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
        fi
        [[ $rc -eq 0 ]] || fail "FASTQ accepted, $fn ($rd): exit status $rc"
        grep -v '^@PG' "$W/out.sam" | cmp -s - "$W/plain.sam" || fail "FASTQ accepted, $fn ($rd): records differ"
        ok "FASTQ accepted, $fn ($rd)"
    done
    rc=0
    "$BWA_MEM3" mem ${flag[@]+"${flag[@]}"} "$R" "$W/empty.fq" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
    [[ $rc -eq 0 ]] || fail "an empty file ($rd): exit status $rc"
    grep -q '^@SQ' "$W/out.sam" || fail "an empty file ($rd): no SAM header on stdout"
    [[ $(grep -vc '^@' "$W/out.sam" || true) -eq 0 ]] || fail "an empty file ($rd): it gave records"
    ok "an empty file is no reads ($rd)"
    # FASTQ whose first header is, as a line, a SAM header line: a read named
    # HD, SQ, ... with a tag in its comment (the form -C passes on).
    for t in HD SQ RG PG CO; do
        awk -v t="$t" 'NR == 1 { print "@" t "\tBC:Z:ACGT\tVN:1.6"; next } { print }' "$W/good.fq" > "$W/tagged.fq"
        rc=0
        "$BWA_MEM3" mem ${flag[@]+"${flag[@]}"} -C "$R" "$W/tagged.fq" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
        [[ $rc -eq 0 ]] || fail "FASTQ read named $t ($rd): exit status $rc"
        [[ $(grep -vc '^@' "$W/out.sam") -eq 20 ]] || fail "FASTQ read named $t ($rd): not 20 records"
        grep -q "^$t"$'\t.*\tBC:Z:ACGT\tVN:1.6$' "$W/out.sam" || fail "FASTQ read named $t ($rd): its record is missing"
        ok "FASTQ read named $t with a tag comment ($rd)"
    done
done

# held_stdin <label> <stderr line> <mem args> -- run mem on a stdin that is
# still open long after its first reads; the error line must appear (the index
# loader may print its remedy after it) and must not wait for stdin to close.
hold=45
held_stdin() {
    local label=$1 line=$2
    shift 2
    exec 3< <(
        cat "$W/good.fq"
        exec sleep "$hold"
    )
    producer=$!
    SECONDS=0
    local rc=0
    "$BWA_MEM3" mem "$@" - <&3 > /dev/null 2> "$W/err.txt" || rc=$?
    local elapsed=$SECONDS
    exec 3<&-
    kill "$producer" 2> /dev/null || true
    producer=
    [[ $rc -eq 1 ]] || fail "$label: exit status $rc, expected 1"
    grep -qxF -- "$line" "$W/err.txt" || fail "$label: stderr lacks '$line'"
    ((elapsed < hold / 2)) || fail "$label: took ${elapsed}s, waiting for stdin to close"
    ok "$label reported in ${elapsed}s with stdin held open"
}
for mode in sam bam; do
    out="$W/no/such/dir/x.$mode"
    if [[ $mode == bam ]]; then
        held_stdin "output open failure ($mode)" "ERROR: failed to open BAM writer at '$out': No such file or directory" --bam -o "$out" "$R"
    else
        held_stdin "output open failure ($mode)" "Error: can't open $out output file" -o "$out" "$R"
    fi
done
held_stdin "index load failure" "ERROR! Unable to open the file: $W/noidx.fa.bwt.2bit.64" "$W/noidx.fa"

# pid_running <pid> -- true if the process exists and is not a zombie. A killed
# orphan stays a zombie, which `kill -0` still finds, until its new parent reaps
# it; in a container without an init process nothing may ever do so.
pid_running() {
    local st
    st=$(ps -o stat= -p "$1" 2> /dev/null) || return 1 # no such process
    st=${st//[[:space:]]/}
    [[ -n $st && $st != Z* ]]
}
# Without a working ps every producer would look stopped.
pid_running "$$" || fail "ps -o stat= -p does not report this script's own process"

# producer_check <label> <started|unstarted> <start of the last stderr
# line> <mem args> -- one input is a `<cmd` producer that starts a background
# descendant (its output redirected, so it does not hold the pipe open), writes
# its own pid and the descendant's, writes its reads, closes its stdout and
# stays alive: it never writes again, so it never takes SIGPIPE. It goes where
# an argument reads PRODUCER, or after the last argument if none does. mem must
# fail well before the producer's hold ends; "started" requires the pids to
# have been written and both processes to be gone after the run (the cleanup
# signals the producer's process group, not only its leader), "unstarted"
# requires that it was never started.
mkdir -p "$W/partial" "$W/trunc"
cp "$W/$REF.bwt.2bit.64" "$W/partial/p.fa.bwt.2bit.64" # the load fails on .ann
for f in "$W/$REF".*; do cp "$f" "$W/trunc/"; done
isz=$(wc -c < "$W/$REF.bwt.2bit.64")
head -c $((isz / 2)) "$W/$REF.bwt.2bit.64" > "$W/trunc/$REF.bwt.2bit.64" # a truncated index file
producer_check() {
    local label=$1 want=$2 line=$3
    shift 3
    pidfile="$W/producer.pid"
    rm -f "$pidfile"
    local rc=0 a placed=0
    local args=()
    export INPUT_ERR_PIDFILE="$pidfile" INPUT_ERR_PRODUCER_HOLD="$hold"
    # shellcheck disable=SC2016 # Expand in the producer shell, never in this script.
    local cmd='<sleep "$INPUT_ERR_PRODUCER_HOLD" > /dev/null & echo "$$ $!" > "$INPUT_ERR_PIDFILE"; cat "$INPUT_ERR_GOOD_FQ"; exec sleep "$INPUT_ERR_PRODUCER_HOLD" > /dev/null'
    for a in "$@"; do
        if [[ $a == PRODUCER ]]; then
            args+=("$cmd")
            placed=1
        else
            args+=("$a")
        fi
    done
    ((placed)) || args+=("$cmd")
    SECONDS=0
    "$BWA_MEM3" mem "${args[@]}" > /dev/null 2> "$W/err.txt" || rc=$?
    ((SECONDS < hold / 2)) || fail "$label: mem took ${SECONDS}s, as if it waited for the producer"
    [[ $rc -eq 1 ]] || fail "$label: exit status $rc, expected 1"
    [[ "$(tail -n 1 "$W/err.txt")" == "$line"* ]] || fail "$label: last stderr line does not start with '$line'"
    if [[ $want == unstarted ]]; then
        # A producer starts within moments of its fork; give it the chance.
        sleep 0.5
        [[ ! -e $pidfile ]] || fail "$label: the producer was started"
    else
        local pid i pids=()
        for ((i = 0; i < 50; ++i)); do
            [[ -s $pidfile ]] && break
            sleep 0.1
        done
        [[ -s $pidfile ]] || fail "$label: the producer was never started"
        read -ra pids < "$pidfile"
        ((${#pids[@]} == 2)) || fail "$label: expected the producer's and its descendant's pids, got '${pids[*]}'"
        # The signal can take a moment to end the process.
        for pid in "${pids[@]}"; do
            for ((i = 0; i < 50; ++i)); do
                pid_running "$pid" || break
                sleep 0.1
            done
        done
        if pid_running "${pids[0]}"; then fail "$label: the producer (pid ${pids[0]}) is still running"; fi
        if pid_running "${pids[1]}"; then fail "$label: the producer's descendant (pid ${pids[1]}) is still running"; fi
    fi
    pidfile=
    ok "$label"
}
producer_check "<cmd producer, output open failure" started "Error: can't open $W/no/such/dir/y.sam output file" \
    -o "$W/no/such/dir/y.sam" "$R"
producer_check "<cmd producer, index load failure" unstarted \
    "ERROR: cannot open $W/partial/p.fa.ann: No such file or directory" "$W/partial/p.fa"
# A truncated occurrence file is rejected by the load's size check.
producer_check "<cmd producer, truncated index file" unstarted \
    "[E::load_index] $W/trunc/$REF.bwt.2bit.64 has an invalid size" "$W/trunc/$REF"
# R1 exists but cannot be opened: R2's producer is never started.
if [[ "$(id -u)" -ne 0 ]]; then
    chmod 000 "$W/unreadable.fq"
    producer_check "<cmd producer as R2, R1 cannot be opened" unstarted \
        "[E::main_mem] fail to open file \`$W/unreadable.fq'." "$R" "$W/unreadable.fq"
    chmod 600 "$W/unreadable.fq"
else
    echo "SKIP: <cmd producer as R2 with an unreadable R1 (running as root)"
fi
# An input error raised while reading (the read counts differ, or the other
# mate has a decode error) exits from inside the reader, before main_mem
# reaches kclose: the producer must be terminated all the same, by both
# readers. The producer gives the 20 reads of good.fq.
cat "$W/good.fq" "$W/half.fq" > "$W/more.fq" # 30 reads
# As R2 against more.fq, the producer's 20 reads end first.
F2_20=${F2/holds 10/holds 20}
for rd in fast orig; do
    flag=()
    [[ $rd == orig ]] && flag=(--legacy-reader)
    producer_check "<cmd producer as R2, the 1st file has fewer reads ($rd)" started \
        "${F1/fast/$rd}" ${flag[@]+"${flag[@]}"} "$R" "$W/half.fq"
    producer_check "<cmd producer as R2, the 2nd file has fewer reads ($rd)" started \
        "${F2_20/fast/$rd}" ${flag[@]+"${flag[@]}"} "$R" "$W/more.fq"
    producer_check "<cmd producer as R1, cut .gz R2 ($rd)" started \
        "[bseq_read_$rd] malformed FASTQ record or read/decode error in the 2nd input" \
        ${flag[@]+"${flag[@]}"} "$R" PRODUCER "$W/trunc_mate.fq.gz"
    # A producer that fails after too few reads: the count error comes first,
    # then the producer's own status.
    rc=0
    # shellcheck disable=SC2016 # Expand in the producer shell, never in this script.
    bad_cmd='<cat "$INPUT_ERR_GOOD_FQ"; exit 3'
    "$BWA_MEM3" mem ${flag[@]+"${flag[@]}"} "$R" "$W/more.fq" "$bad_cmd" > /dev/null 2> "$W/err.txt" || rc=$?
    [[ $rc -eq 1 ]] || fail "<cmd producer that fails after too few reads ($rd): exit status $rc, expected 1"
    [[ "$(tail -n 2 "$W/err.txt" | head -n 1)" == "${F2_20/fast/$rd}"* ]] \
        || fail "<cmd producer that fails after too few reads ($rd): the count error is not the line before the last"
    [[ "$(tail -n 1 "$W/err.txt")" == "ERROR: input command \`$bad_cmd' exited with status 3" ]] \
        || fail "<cmd producer that fails after too few reads ($rd): its exit status is not on the last line"
    ok "<cmd producer that fails after too few reads ($rd)"
done
