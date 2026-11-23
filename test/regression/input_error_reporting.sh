#!/usr/bin/env bash
# Regression: input errors and reader warnings of the first slice are reported
# as they were before the first slice was read ahead.
#
# With the fast reader and local or stdin inputs, `mem` opens its inputs and
# reads the first slice on a helper thread while the index loads. The reader's
# messages from that read are held back and printed when the pipeline takes
# the slice. A malformed record there does not exit at once: the reader
# records the error and returns no reads, which looks exactly like a clean end
# of input unless the held error is replayed. The oracle is pinned, not a
# second binary: messages and exit statuses that do not depend on the
# read-ahead. The legs that check that it ran need it, and its `-v 4` lines:
# every `engaged ... yes` leg (a local file, a pair, stdin, a gzip file, a
# BGZF file with and without BWA_MEM3_BGZF_THREADS=2, process substitution,
# FIFOs whose writers start late), the `[0000] bgzf_threads:` checks (which
# also need a build that prints that line), and the `read_ahead_ran` checks
# on the truncated gzip and BGZF legs. Every other leg passes against a build
# without the read-ahead too.
#
#   - the read-ahead runs (its `-v 4` line) for a local file, a gzip and a
#     BGZF file (serial and with decode workers, whose start its `-v 4` line
#     reports), stdin, process substitution and named FIFOs whose writers
#     start late, and not for a `<cmd` input or under --legacy-reader, so the
#     legs below exercise it; the process-substitution and FIFO runs give the
#     plain files' records, and so does a BGZF block followed by a plain gzip
#     member (serial, with decode workers, and under --legacy-reader);
#   - a malformed record in the first slice (single-end at -t 1 and -t 4,
#     record 0 or, with -C and comments, record 5; paired-end with the bad
#     record first in either file; on stdin; while draining the 2nd file
#     after an empty 1st file), and a gzip or BGZF input truncated mid-way
#     (BGZF read serially and by decode workers): exit 1 with the reader's
#     error as the last stderr line, the SAM header on stdout and no
#     alignment records -- never an empty run that exits 0;
#   - a malformed record in a later batch (-K): exit 1, error last;
#   - --legacy-reader (no read-ahead) with a malformed first record: exit 1
#     with bseq_read_orig's error last;
#   - paired files with different read counts: exit 0 with the "fewer
#     sequences" warning and the records --legacy-reader (no read-ahead)
#     gives, so the pairing, not only the count; with an empty 1st file (the
#     warning comes from the read-ahead itself), the header only;
#   - where the held lines print: a settings warning after the index load
#     and before the pipeline set-up ends, the first-slice warning and the
#     first `read_chunk` line after it, and the `[M::kt_pipeline] read N
#     sequences` line text unchanged;
#   - -p with a second file: the "second query file is ignored" warning;
#   - an R2 that exists but cannot be opened: exit 1 with the open error
#     (skipped as root);
#   - --alt-project with a `.alt` that has no usable line, an error raised
#     after the index load while the first slice read during it is held: exit
#     1 with the error last. The return drops that slice and closes the
#     readers the read-ahead opened; on the ASan build (CI) LeakSanitizer
#     fails the run if it does not;
#   - an output file that cannot be opened (SAM and --bam), and a missing
#     index, while stdin stays open after its first reads: the error comes at
#     once, not after the producer closes stdin. The read-ahead reads the
#     first slice in full before it returns, so with stdin held open it is
#     still blocked when the error comes, and the run must not wait for it;
#   - a `<cmd` input is not opened before the load: an index load failure
#     (one that exits, and a truncated index file) never starts its producer,
#     nor does R2's when R1 cannot be opened; after an output open failure
#     the producer that was started is not left running.
#
# Env:
#   BWA_MEM3            -- the bwa-mem3 binary
#   INPUT_ERR_PHIX_FA   -- the committed test/fixtures/phix.fa
#   INPUT_ERR_WORK_DIR  -- scratch directory (created); each run works in a
#                          new child directory of it, so a rerun starts clean,
#                          removed when the run passes and kept when it fails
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
    if [[ -n $pidfile && -s $pidfile ]]; then kill -9 "$(cat "$pidfile")" 2> /dev/null || true; fi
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
cp "$INPUT_ERR_PHIX_FA" "$W/phix.fa" || fail "copy reference"
"$BWA_MEM3" index "$W/phix.fa" > /dev/null 2>&1 || fail "index"

# 20 error-free 100 bp reads from phix, one every 200 bases.
awk '!/^>/ { s = s $0 } END {
    q = sprintf("%100s", ""); gsub(/ /, "I", q)
    for (i = 0; i < 20; ++i) printf "@r%d\n%s\n+\n%s\n", i, substr(s, 1 + 200 * i, 100), q
}' "$W/phix.fa" > "$W/good.fq" || fail "generate reads"
[[ $(wc -l < "$W/good.fq") -eq 80 ]] || fail "generated read count"
# Their mates: the same names, the next 100 bases, so a read paired with the
# wrong mate (or with its mate's role) changes the records.
awk '!/^>/ { s = s $0 } END {
    q = sprintf("%100s", ""); gsub(/ /, "I", q)
    for (i = 0; i < 20; ++i) printf "@r%d\n%s\n+\n%s\n", i, substr(s, 101 + 200 * i, 100), q
}' "$W/phix.fa" > "$W/mate.fq" || fail "generate mates"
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

R=$W/phix.fa
E1='[bseq_read_fast] malformed FASTQ record or read/decode error in the 1st input (record 0)'
E2='[bseq_read_fast] malformed FASTQ record or read/decode error in the 2nd input (record 0)'
E5='[bseq_read_fast] malformed FASTQ record or read/decode error in the 1st input (record 5)'
ED='[bseq_read_fast] malformed FASTQ record or read/decode error in the 2nd input while draining after the 1st input ended'
EL='[bseq_read_orig] malformed FASTQ record or read/decode error in the 1st input (record 0)'
W1='[W::bseq_read_fast] the 1st file has fewer sequences.'
W2='[W::bseq_read_fast] the 2nd file has fewer sequences.'
# engaged <label> <yes|no> <mem args> -- whether the read-ahead ran.
PR_LINE='[0000] first slice read during the index load'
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
expect "malformed R2 while draining after an empty R1" 1 "$ED" fatal -- "$R" "$W/empty.fq" "$W/bad_first.fq"
expect "malformed first record, stdin" 1 "$E1" fatal -- "$R" - < "$W/bad_first.fq"
# The truncated compressed inputs run at -v 4, so each shows in the same run
# that the read-ahead read it (and, with BWA_MEM3_BGZF_THREADS=2, that the
# decode workers started): the error is held back and replayed, not printed by
# a read on the pipeline.
read_ahead_ran() { # <label> [the -v 4 workers line]
    grep -qxF -- "$PR_LINE" "$W/err.txt" || fail "$1: the read-ahead did not run"
    [[ -z ${2:-} ]] || grep -qxF -- "$2" "$W/err.txt" || fail "$1: stderr lacks '$2'"
}
expect "truncated gzip input" 1 "$E1" fatal -- -v 4 "$R" "$W/trunc.fq.gz"
read_ahead_ran "truncated gzip input"
BWA_MEM3_BGZF_THREADS=0 expect "truncated BGZF input" 1 "$E1" fatal -- -v 4 "$R" "$W/trunc.bgzf.fq.gz"
read_ahead_ran "truncated BGZF input" '[0000] bgzf_threads: 0 decode workers started'
BWA_MEM3_BGZF_THREADS=2 expect "truncated BGZF input, decode workers" 1 "$E1" fatal -- -v 4 "$R" "$W/trunc.bgzf.fq.gz"
read_ahead_ran "truncated BGZF input, decode workers" '[0000] bgzf_threads: 2 decode workers started'
# -K 1000 reads 10 records a batch, so the bad record is read in batch 3.
expect "malformed record in a later batch (-K)" 1 "$E1" last -- -K 1000 "$R" "$W/bad_last.fq"
expect "malformed first record, --legacy-reader" 1 "$EL" fatal -- --legacy-reader "$R" "$W/bad_first.fq"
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
# leg), so the first slice was read during the load and is dropped here.
for f in "$W"/phix.fa.*; do
    ln -sf "$f" "$W/altphix.fa${f#"$W/phix.fa"}" || fail "link the index for the .alt leg"
done
printf 'chrNotThere\t0\tphix\t1\t60\t10M\t*\t0\t0\t*\t*\n' > "$W/altphix.fa.alt"
expect "--alt-project with no usable ALT, after the read-ahead" 1 \
    "[E::main_mem] --alt-project: no ALT contig in $W/altphix.fa.alt has a usable alignment (see any [W::alt_lift_load] warnings above for the lines it skipped)" \
    last -- --alt-project keep-alt "$W/altphix.fa" "$W/good.fq"
# same_as_legacy <label> <mem args> -- the records of the run just made (in
# out.sam) are those --legacy-reader (bseq_read_orig, no read-ahead) gives for
# the same arguments: which reads were paired, not only how many records.
same_as_legacy() {
    local label=$1
    shift
    grep -v '^@PG' "$W/out.sam" > "$W/fast.sam" || fail "$label: no output"
    "$BWA_MEM3" mem --legacy-reader "$@" > "$W/legacy.out" 2> /dev/null || fail "$label: the --legacy-reader run failed"
    grep -v '^@PG' "$W/legacy.out" > "$W/legacy.sam" || fail "$label: no --legacy-reader output"
    cmp -s "$W/fast.sam" "$W/legacy.sam" || fail "$label: records differ from --legacy-reader's"
    ok "$label: records match --legacy-reader's"
}
expect "2nd file has fewer reads" 0 "$W2" 20 -- "$R" "$W/good.fq" "$W/mate_half.fq"
same_as_legacy "2nd file has fewer reads" "$R" "$W/good.fq" "$W/mate_half.fq"
expect "1st file has fewer reads" 0 "$W1" 20 -- "$R" "$W/half.fq" "$W/mate.fq"
same_as_legacy "1st file has fewer reads" "$R" "$W/half.fq" "$W/mate.fq"
expect "-p ignores a second file" 0 "[W::main_mem] when '-p' is in use, the second query file is ignored." 20 -- \
    -p "$R" "$W/good.fq" "$W/good.fq"

expect "empty 1st file" 0 "$W1" header -- -t 1 "$R" "$W/empty.fq" "$W/good.fq"
in_order "empty 1st file: warning where the first read prints it" "$W/err.txt" \
    '* Done reading Index!!' '* Threads used (compute): 1' "$W1" '[0000] read_chunk: '

rc=0
BWA_MEM3_COHORT_SLICES=zz "$BWA_MEM3" mem -t 1 "$R" "$W/good.fq" > "$W/out.sam" 2> "$W/err.txt" || rc=$?
[[ $rc -eq 0 ]] || fail "held lines: exit status $rc"
in_order "held lines print where they did" "$W/err.txt" \
    '* Done reading Index!!' \
    "WARNING: BWA_MEM3_COHORT_SLICES='zz' is not an integer in 0..20; ignoring it and using 6" \
    '* Threads used (compute): 1' \
    '[0000] read_chunk: ' \
    $'\t[0000][ M::kt_pipeline] read 20 sequences (2000 bp)...'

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
        held_stdin "output open failure ($mode)" "ERROR: failed to open BAM writer at '$out'" --bam -o "$out" "$R"
    else
        held_stdin "output open failure ($mode)" "Error: can't open $out output file" -o "$out" "$R"
    fi
done
held_stdin "index load failure" "ERROR! Unable to open the file: $W/noidx.fa.bwt.2bit.64" "$W/noidx.fa"

# producer_check <label> <started|unstarted> <start of the last stderr
# line> <mem args before the input> -- the input is a `<cmd` producer that
# writes its pid, its reads, and then stays silent. mem must fail; "started"
# requires the pid to have been written and the process to be gone after the
# run, "unstarted" requires that it was never started.
mkdir -p "$W/partial" "$W/trunc"
cp "$W/phix.fa.bwt.2bit.64" "$W/partial/p.fa.bwt.2bit.64" # the load fails on .ann
for f in "$W"/phix.fa.*; do cp "$f" "$W/trunc/"; done
isz=$(wc -c < "$W/phix.fa.bwt.2bit.64")
head -c $((isz / 2)) "$W/phix.fa.bwt.2bit.64" > "$W/trunc/phix.fa.bwt.2bit.64" # a truncated index file
producer_check() {
    local label=$1 want=$2 line=$3
    shift 3
    pidfile="$W/producer.pid"
    rm -f "$pidfile"
    local rc=0
    export INPUT_ERR_PIDFILE="$pidfile" INPUT_ERR_PRODUCER_HOLD="$hold"
    # shellcheck disable=SC2016 # Expand in the producer shell, never in this script.
    "$BWA_MEM3" mem "$@" '<echo $$ > "$INPUT_ERR_PIDFILE"; cat "$INPUT_ERR_GOOD_FQ"; exec sleep "$INPUT_ERR_PRODUCER_HOLD"' \
        > /dev/null 2> "$W/err.txt" || rc=$?
    [[ $rc -eq 1 ]] || fail "$label: exit status $rc, expected 1"
    [[ "$(tail -n 1 "$W/err.txt")" == "$line"* ]] || fail "$label: last stderr line does not start with '$line'"
    if [[ $want == unstarted ]]; then
        # A producer starts within moments of its fork; give it the chance.
        sleep 0.5
        [[ ! -e $pidfile ]] || fail "$label: the producer was started"
    else
        local pid i
        for ((i = 0; i < 50; ++i)); do
            [[ -s $pidfile ]] && break
            sleep 0.1
        done
        [[ -s $pidfile ]] || fail "$label: the producer was never started"
        pid=$(cat "$pidfile")
        # A killed producer can linger briefly as a zombie until it is reaped.
        for ((i = 0; i < 50; ++i)); do
            kill -0 "$pid" 2> /dev/null || break
            sleep 0.1
        done
        if kill -0 "$pid" 2> /dev/null; then fail "$label: the producer (pid $pid) is still running"; fi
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
    "[E::load_index] $W/trunc/phix.fa.bwt.2bit.64 has an invalid size" "$W/trunc/phix.fa"
# R1 exists but cannot be opened: R2's producer is never started.
if [[ "$(id -u)" -ne 0 ]]; then
    chmod 000 "$W/unreadable.fq"
    producer_check "<cmd producer as R2, R1 cannot be opened" unstarted \
        "[E::main_mem] fail to open file \`$W/unreadable.fq'." "$R" "$W/unreadable.fq"
    chmod 600 "$W/unreadable.fq"
else
    echo "SKIP: <cmd producer as R2 with an unreadable R1 (running as root)"
fi
