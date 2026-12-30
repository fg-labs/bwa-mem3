#!/usr/bin/env bash
# test/regression/fastq_list_cli.sh
#
# `mem --fastq-list` (#1025): what it refuses, what it says, and its header.
# fastq_list_identity.sh checks the records.
#
#  1. Usage errors: FASTQs on the command line, -R, the option given twice, -p
#     with a two-file row, and an -H @RG (text or file) with a row's ID.
#  2. Errors in the manifest and in the files it names: no manifest, a bad
#     column, a missing or unreadable file or a directory (each naming the
#     manifest line, and that paths are relative to the working directory), one
#     file or FIFO in two rows through a link, and -o naming an input or the
#     manifest. A FIFO, with no writer, is not opened by these checks.
#     Every one exits 1 before the index is looked at (most name one that does
#     not exist; a bad last row is tried with a real one) and leaves -o as it was.
#  3. A row whose files turn out bad during the run exits 1 with a message naming
#     the row: a compression format mem does not read, mates with different
#     names, and, with --legacy-reader too, a malformed record, a damaged .gz and files with
#     different read counts, also when one is empty. (Other text is not refused:
#     as on the command line, a file with no FASTQ or FASTA record is a row with
#     no reads, and other text may be read as records.)
#  4. Runs that succeed: an -H @RG with another ID is kept; -v 3 gives one line
#     a row and one with the number of samples; a row with no
#     reads warns, naming the row, and exits 0; @PG has the command line only;
#     relative paths follow the working directory, not the manifest; one
#     row's files are open at a time; a bad BWA_MEM3_BGZF_THREADS warns once.
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
#   FIXTURES — directory with phix.fa and reads.fa (default: test/fixtures)
set -euo pipefail

if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
case "$BWA_MEM3" in
    /*) BIN="$BWA_MEM3" ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[[ -x "$BIN" ]] || {
    echo "FAIL: BWA_MEM3 ($BIN) is not executable" >&2
    exit 1
}
FIXTURES="$(cd "${FIXTURES:-$(dirname "${BASH_SOURCE[0]}")/../fixtures}" && pwd)"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
fails=0
bad() {
    echo "FAIL: $*" >&2
    sed 's/^/    /' stderr | tail -5 >&2
    fails=$((fails + 1))
}

cp "$FIXTURES/phix.fa" ref.fa
"$BIN" index ref.fa > stderr 2>&1 || {
    echo "FAIL: index build failed" >&2
    exit 1
}
awk '/^>/ { name = $1; next } { print name "\n" $0 }' "$FIXTURES/reads.fa" > all.fa
head -20 all.fa > a.fa
head -20 all.fa > b.fa
head -12 all.fa > short.fa
: > none.fa
mkdir dir
ln -s a.fa link.fa
mkfifo fifo
list() { # list FILE LINE...: write a manifest
    local file="$1"
    shift
    printf '%s\n' "$@" > "$file"
}
SE="RGID,RGSM,Read1File"
PE="RGID,RGSM,Read1File,Read2File"
list ok.csv "$SE" "a,s1,a.fa" "b,s2,b.fa"

# refused NAME MESSAGE ARGS...: mem ARGS exits 1 with MESSAGE, before the index
# (args name one that does not exist) and leaving the -o file alone.
refused() {
    local name="$1" want="$2" rc=0 pid tries=0
    shift 2
    echo old > out.sam
    "$BIN" mem -o out.sam "$@" > stdout 2> stderr &
    pid=$!
    # A FIFO opened by mistake would block for ever.
    while kill -0 "$pid" 2> /dev/null && [[ $((tries += 1)) -le 600 ]]; do sleep 0.1; done
    kill "$pid" 2> /dev/null && {
        bad "$name: still running after 60 s"
        return
    }
    wait "$pid" || rc=$?
    if [[ $rc -ne 1 ]]; then
        bad "$name: exit $rc, not 1"
    elif ! grep -qF -- "$want" stderr; then
        bad "$name: no message '$want'"
    elif grep -q 'Ref file' stderr; then
        bad "$name: refused only after the index load began"
    elif [[ "$(cat out.sam)" != old || -s stdout ]]; then
        bad "$name: something was written"
    else
        echo "PASS: refused: $name"
    fi
}

# --- 1. usage ----------------------------------------------------------------
NOREF=no-such-index
refused "FASTQs on the command line" "names the FASTQ files, so give only <idxbase>" --fastq-list ok.csv $NOREF a.fa
refused "-R" "gives each row its read group, so -R can't be used" --fastq-list ok.csv -R '@RG\tID:x' $NOREF
refused "the option twice" "--fastq-list is given twice" -H '@CO\tx' -R '@RG\tID:x' --fastq-list ok.csv --fastq-list ok.csv $NOREF
refused "a later usage error" "--alt-project-min-gap requires --alt-project" \
    --alt-project-min-gap 3 --fastq-list ok.csv $NOREF
list pe.csv "$PE" "a,s1,a.fa," "b,s2,b.fa,short.fa"
refused "-p with a two-file row" "ERROR: pe.csv:3: -p reads both mates from Read1File" -p --fastq-list pe.csv $NOREF
refused "an -H @RG with a row's ID" "ERROR: ok.csv:3: read group ID 'b' is also that of an @RG line from -H" \
    -H '@CO\tx' -H '@RG\tSM:q\tID:b\tLB:l' --fastq-list ok.csv $NOREF
printf '@RG\tID:other\r\n@RG\tID:a\r\n' > header.txt
refused "an -H file, with CRLF, with a row's ID" "ERROR: ok.csv:2: read group ID 'a' is also" -H header.txt --fastq-list ok.csv $NOREF
rc=0
"$BIN" mem --fastq-list ok.csv > stdout 2> stderr || rc=$?
if [[ $rc -eq 1 ]] && grep -q '^Usage: bwa-mem3 mem' stderr && grep -q -- '--fastq-list <list.csv> <idxbase>' stderr; then
    echo "PASS: no <idxbase> prints the usage"
else
    bad "no <idxbase>: exit $rc, or no usage"
fi

# --- 2. the manifest and its files -------------------------------------------
refused "no manifest" "ERROR: no.csv: cannot open the file" --fastq-list no.csv $NOREF
list column.csv "RGID,Read1File,Read2" "a,a.fa,"
refused "a bad column" "ERROR: column.csv:1: unknown column 'Read2'" --fastq-list column.csv $NOREF
REL="(paths are relative to the working directory)"
list missing.csv "$PE" "a,s1,a.fa," "b,s2,b.fa,no.fa"
refused "a missing file" "ERROR: missing.csv:3: cannot read Read2File 'no.fa': No such file or directory $REL" \
    --fastq-list missing.csv $NOREF
list dir.csv "$SE" "a,s1,dir"
refused "a directory" "ERROR: dir.csv:2: cannot read Read1File 'dir': is a directory $REL" --fastq-list dir.csv $NOREF
cp a.fa locked.fa
chmod 000 locked.fa
if [[ -r locked.fa ]]; then
    echo "SKIP: an unreadable file (this user reads every file)"
else
    list locked.csv "$SE" "a,s1,locked.fa"
    refused "an unreadable file" "ERROR: locked.csv:2: cannot read Read1File 'locked.fa': Permission denied $REL" \
        --fastq-list locked.csv $NOREF
fi
list twice.csv "$PE" "a,s1,a.fa," "b,s2,b.fa,link.fa"
refused "one file in two rows" "ERROR: twice.csv:3: Read2File 'link.fa' is the same file as 'a.fa' on line 2" \
    --fastq-list twice.csv $NOREF
ln -s fifo fifolink
list fifotwice.csv "$SE" "a,s1,fifo" "b,s2,fifolink"
refused "one FIFO in two rows" "ERROR: fifotwice.csv:3: Read1File 'fifolink' is the same file as 'fifo' on line 2" \
    --fastq-list fifotwice.csv $NOREF
list fifo.csv "$SE" "a,s1,fifo" "b,s2,no.fa"
refused "a missing file after a FIFO" "ERROR: fifo.csv:3: cannot read Read1File 'no.fa'" --fastq-list fifo.csv $NOREF
# The whole list is checked before anything else starts: the last of five rows is
# bad, and here the index is a real one, which a run that got further would load.
for k in 1 2 3; do cp a.fa "good$k.fa"; done
GOOD=("$PE" "a,s1,a.fa," "b,s2,b.fa,short.fa" "c,s3,good1.fa," "d,s4,good2.fa,good3.fa")
list last.csv "${GOOD[@]}" "e,s5,no.fa,"
refused "a missing file in the last row" "ERROR: last.csv:6: cannot read Read1File 'no.fa'" --fastq-list last.csv ref.fa
list last.csv "${GOOD[@]}" "e,s5,dir,"
refused "a directory in the last row" "ERROR: last.csv:6: cannot read Read1File 'dir'" --fastq-list last.csv ref.fa
list last.csv "${GOOD[@]}" "e,s5,link.fa,"
refused "a file named again in the last row" "ERROR: last.csv:6: Read1File 'link.fa' is the same file as 'a.fa' on line 2" \
    --fastq-list last.csv ref.fa
list last.csv "${GOOD[@]}" "e,s5"
refused "a last row with too few fields" "ERROR: last.csv:6: " --fastq-list last.csv ref.fa

# aliased NAME FILE MANIFEST INPUT: -o FILE is refused as the input INPUT, and
# FILE is unchanged.
aliased() {
    local rc=0
    cp "$2" before
    "$BIN" mem -o "$2" -H '@CO\tx' --fastq-list "$3" $NOREF > stdout 2> stderr || rc=$?
    if [[ $rc -eq 1 ]] && grep -qF "is the same file as the input '$4'" stderr && cmp -s before "$2"; then
        echo "PASS: refused: -o is $1"
    else
        bad "-o is $1: exit $rc, no alias error, or the file changed"
    fi
}
aliased "a row's Read1File, through a link" link.fa ok.csv a.fa
list alias.csv "$PE" "a,s1,a.fa," "b,s2,b.fa,short.fa"
aliased "a row's Read2File" short.fa alias.csv short.fa
aliased "the manifest" ok.csv ok.csv ok.csv

# --- 3. a bad file met during the run -----------------------------------------
printf 'BZh91AY&SY\0\0\0\0\0\0' > reads.bz2
head -4 all.fa | awk '/^>/ { print "@" substr($0, 2); next } { print; print "+"; print "II" }' > malformed.fq
list later.csv "$SE" "a,s1,a.fa" "b,s2,reads.bz2"
list malformed.csv "$SE" "a,s1,a.fa" "b,s2,malformed.fq"
list first.csv "$SE" "b,s2,malformed.fq" "a,s1,a.fa"
sed 's/^>/>other/' b.fa > other.fa
list mates.csv "$PE" "a,s1,a.fa," "b,s2,b.fa,other.fa"
# A path longer than the reader's 512-byte message buffer.
long="$(printf '%0200d/' 0 0 0)"
mkdir -p "$long"
cp first.csv "$long/first.csv"
# stops NAME PREFIX ARGS...: exit 1, with a message that starts with PREFIX, the
# last line on stderr but for a blank one (err_fatal_quick prints one message).
stops() {
    local name="$1" want="$2" rc=0
    shift 2
    "$BIN" mem "$@" ref.fa > stdout 2> stderr || rc=$?
    if [[ $rc -eq 1 ]] && grep . stderr | tail -1 | grep -qF -- "] $want"; then
        echo "PASS: stops on $name"
    else
        bad "$name: exit $rc, or the last line is no message starting '$want'"
    fi
}
stops "a later row of bzip2" "later.csv:3: unsupported compression format" --fastq-list later.csv
stops "mates with different names" "mates.csv:3: paired reads have different names" --fastq-list mates.csv
stops "mates with different names, --bam" "mates.csv:3: paired reads have different names" --bam --fastq-list mates.csv
stops "a malformed record in a later row" "malformed.csv:3: malformed FASTQ record" --fastq-list malformed.csv
printf 'r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n' > aln.sam
list sam.csv "$SE" "a,s1,a.fa" "b,s2,aln.sam"
stops "a SAM file in a later row" "sam.csv:3: input \`aln.sam' is SAM, not FASTQ or FASTA" --fastq-list sam.csv
stops "a SAM file in a later row, --legacy-reader" "sam.csv:3: input \`aln.sam' is SAM, not FASTQ or FASTA" \
    --legacy-reader --fastq-list sam.csv
stops "a malformed record in the first row" "first.csv:2: malformed FASTQ record" --fastq-list first.csv
stops "a malformed record, under a long path" "${long}first.csv:2: malformed FASTQ record" --fastq-list "${long}first.csv"
stops "a malformed record, --legacy-reader" "malformed.csv:3: malformed FASTQ record" --legacy-reader --fastq-list malformed.csv
# A damaged .gz: cut short, which --legacy-reader learns of only when it closes
# the file, after the row's last read, and with a wrong checksum.
gzip -c a.fa > whole.gz
head -c $(($(wc -c < whole.gz) - 8)) whole.gz > cut.gz
{ cat cut.gz && printf 'badcksum'; } > crc.gz
for gz in cut crc; do
    list gz1.csv "$SE" "b,s2,$gz.gz" "a,s1,a.fa"
    list gz2.csv "$SE" "a,s1,a.fa" "b,s2,$gz.gz"
    for reader in "" --legacy-reader; do
        stops "a damaged .gz ($gz) in the first row${reader:+, $reader}" "gz1.csv:2: " ${reader:+"$reader"} --fastq-list gz1.csv
        stops "a damaged .gz ($gz) in a later row${reader:+, $reader}" "gz2.csv:3: " ${reader:+"$reader"} --fastq-list gz2.csv
    done
done
# Paired files with different read counts, in the first row, whose reads are
# taken ahead of the index load, and in a later one.
EVEN="(paired files must hold the same number of reads)"
for reader in "" --legacy-reader; do
    for files in "2nd 6 b.fa,short.fa" "1st 6 short.fa,b.fa" "2nd 0 b.fa,none.fa" "1st 0 none.fa,b.fa"; do
        read -r which n pair <<< "$files"
        list uneven1.csv "$PE" "b,s2,$pair" "a,s1,a.fa,"
        list uneven2.csv "$PE" "a,s1,a.fa," "b,s2,$pair"
        for at in uneven1.csv:2 uneven2.csv:3; do
            stops "a $which file of $n reads, $at${reader:+, $reader}" \
                "$at: the $which file has fewer sequences: it holds $n $EVEN" ${reader:+"$reader"} --fastq-list "${at%:*}"
        done
    done
done

# --- 4. runs that succeed --------------------------------------------------------
# runs NAME ARGS...: mem ARGS exits 0.
runs() {
    local name="$1" rc=0
    shift
    "$BIN" mem "$@" > stdout 2> stderr || rc=$?
    [[ $rc -eq 0 ]] || bad "$name: exit $rc"
}
# verdict NAME PROBLEM CONDITION...: PASS NAME if the command CONDITION succeeds.
verdict() {
    local name="$1" problem="$2"
    shift 2
    if "$@"; then echo "PASS: $name"; else bad "$problem"; fi
}
# expect NAME FILE LINE: FILE has LINE, exactly once.
expect() {
    if [[ $(grep -cxF -- "$3" "$2" || true) -eq 1 ]]; then
        echo "PASS: $1"
    else
        bad "$1: not exactly one line '$3' in $2"
    fi
}

cp b.fa b2.fa
cp none.fa none1.fa
cp none.fa none2.fa
list rows.csv "$PE" "a,s1,a.fa," "b,s2,b.fa,b2.fa" "c,s1,none.fa," "d,s1,none1.fa,none2.fa"
runs "four rows" -t 2 -H '@RG\tID:a1\tSM:s9' -H '@PG\tID:a' --fastq-list rows.csv ref.fa
verdict "a good list goes on to load the index" "no 'Ref file' line, so refused() cannot tell when the index load began" \
    grep -q 'Ref file' stderr
printf '@RG\tID:a1\tSM:s9\n@RG\tID:a\tSM:s1\n@RG\tID:b\tSM:s2\n@RG\tID:c\tSM:s1\n@RG\tID:d\tSM:s1\n' > want
if cmp -s want <(grep '^@RG' stdout); then
    echo "PASS: the header has -H's read group, then each row's"
else
    bad "@RG lines are not -H's and the rows'"
fi
if [[ $(grep '^@PG' stdout | grep -c 'a\.fa\|b\.fa') -eq 0 ]] && grep -q '^@PG.*--fastq-list rows.csv ref.fa' stdout; then
    echo "PASS: @PG has the command line and not the FASTQ names"
else
    bad "@PG names a FASTQ file, or not the manifest"
fi
expect "-v 3 line of a one-file row" stderr "[M::main_mem] rows.csv:2: read group a: a.fa"
expect "-v 3 line of a two-file row" stderr "[M::main_mem] rows.csv:3: read group b: b.fa b2.fa"
expect "-v 3 line of the samples" stderr "[M::main_mem] rows.csv: 4 row(s), 4 read group(s), 2 sample(s) (distinct SM values)"
expect "a row with no reads warns" stderr \
    "[W::main_mem] rows.csv:4: no reads in \`none.fa'; the row's read group is still in the header"
expect "so does a two-file row" stderr \
    "[W::main_mem] rows.csv:5: no read pairs in \`none1.fa' and \`none2.fa'; the row's read group is still in the header"
runs "-v 1" -v 1 --fastq-list rows.csv ref.fa
if grep -q 'M::main_mem. rows.csv\|W::main_mem' stderr; then bad "-v 1 still prints the row lines"; else echo "PASS: -v 1 prints no row lines"; fi

# --insert-size-file is unused only when no row is paired.
printf '# bwa-mem3 pestat format 1\nmode\tstandard\norientation\tlow\thigh\tavg\tstd\tfailed\n' > stats.tsv
printf '%s\n' 'FF 0 0 0 0 1' 'FR 100 900 500 100 0' 'RF 0 0 0 0 1' 'RR 0 0 0 0 1' | tr ' ' '\t' >> stats.tsv
UNUSED="insert-size-file stats.tsv is not used: the input is single-end"
runs "--insert-size-file, one row paired" --insert-size-file stats.tsv --fastq-list rows.csv ref.fa
verdict "--insert-size-file with a paired row does not warn" "a list with a paired row warned that it is single-end" \
    test "$(grep -c -- "$UNUSED" stderr || true)" -eq 0
runs "--insert-size-file, no row paired" --insert-size-file stats.tsv --fastq-list ok.csv ref.fa
expect "--insert-size-file with no paired row warns" stderr \
    "[W::main_mem] --$UNUSED (give a Read2File, or -p for interleaved pairs)"

mkdir sub
cp ok.csv sub/ok.csv
runs "a manifest in another directory" --fastq-list sub/ok.csv ref.fa
verdict "paths follow the working directory, not the manifest's" "a manifest in another directory: records are missing" \
    test "$(grep -vc '^@' stdout || true)" -ge 20
runs "every row empty" --fastq-list <(printf 'RGID,Read1File\na,none.fa\n') ref.fa
verdict "a manifest from a pipe, of one empty row, gives a header only" "one empty row: not just a header with its @RG" \
    test "$(grep -c '^@RG' stdout || true)/$(grep -vc '^@' stdout || true)" = 1/0

# 200 rows of one file and 50 of two, under a limit of 64 open files.
many=()
for ((k = 0; k < 250; ++k)); do
    cp a.fa "m$k.fa"
    r2=""
    [[ $k -lt 200 ]] || { r2="n$k.fa" && cp a.fa "$r2"; }
    many+=("r$k,s,m$k.fa,$r2")
done
list many.csv "$PE" "${many[@]}"
rc=0
(ulimit -n 64 && exec "$BIN" mem --fastq-list many.csv ref.fa) > stdout 2> stderr || rc=$?
verdict "one row's files are open at a time" "250 rows under ulimit -n 64: exit $rc, or records are missing" \
    test "$rc/$(grep -vc '^@' stdout || true)" = 0/3000

for t in 2 32; do
    BWA_MEM3_BGZF_THREADS=x runs "a bad BWA_MEM3_BGZF_THREADS at -t $t" -t "$t" --fastq-list rows.csv ref.fa
    want="ignoring it and using 0"
    [[ $t -eq 2 ]] || want="ignoring it and using 2 for one-file rows and 1 for two-file rows"
    expect "a bad BWA_MEM3_BGZF_THREADS warns once at -t $t" stderr \
        "WARNING: BWA_MEM3_BGZF_THREADS='x' is not a number from 0 to 64; $want"
    verdict "and nothing else about it" "-t $t: more than one line about BWA_MEM3_BGZF_THREADS" \
        test "$(grep -c "BWA_MEM3_BGZF_THREADS='" stderr || true)" -eq 1
done

if [[ $fails -ne 0 ]]; then
    echo "FAIL: $fails check(s) failed" >&2
    exit 1
fi
echo "PASS: fastq_list_cli.sh"
