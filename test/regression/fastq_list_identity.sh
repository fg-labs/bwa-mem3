#!/usr/bin/env bash
# test/regression/fastq_list_identity.sh
#
# `mem --fastq-list` (#1025): the records of a manifest are, byte for byte and
# in row order, those of running each row alone with its own -R.
#
# Every mode below runs its rows once each on their own and once as a manifest,
# at -t 1 and at -t 4, and compares the records and the @RG header lines:
#   fast       --fast: single-end and two-file rows mixed, with an empty row in
#              the middle, a row that ends exactly on a batch boundary, a row
#              read from a FIFO, and two rows that share a read group
#   permuted   the same rows in reverse: only the order of the rows' blocks
#              changes (the FIFO row is then the first)
#   smart      -p --fast: interleaved rows, with unpaired reads among the pairs
#   sliced     every batch read in slices (BWA_MEM3_COHORT_SLICE_ALL)
#   legacy     --legacy-reader
#   gz, bgzf   gzip rows among plain ones; BGZF rows with two decode workers
#   compat     --compat=bwa-mem2
#   bam0, bam1 --bam=0 (which streams only the last item of the last row), and --bam=1 with --fast and -I, comparing the encoded
#              BAM records
#   meth       --meth, on an index with a .alt file
#   altproj    --alt-project keep-alt
#   isf        --fast --insert-size-file, from pestat on the first of two rows
#
# The rows differ in read length and insert size and span several batches, over
# a reference whose 600 bp block is copied 26 times, 800 bp apart. Reads from
# the copies tie, so a read-ID base carried from one row to the next changes
# their records; and under --fast the insert-size bound of the previous batch
# decides which copies a mate keeps, so a bound carried over does too. The
# script checks that the fixture can show both: a row's records change when it
# follows another row in one input, and with the mate window set to the previous
# row's bound.
#
# Inputs:
#   BWA_MEM3 — path to the bwa-mem3 binary under test
# python3 generates the reads and decodes the BAM. No more than 4 threads run at
# a time.
set -euo pipefail

if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
command -v python3 > /dev/null 2>&1 || fail "python3 not on PATH (it generates the reads)"
case "$BWA_MEM3" in
    /*) BIN="$BWA_MEM3" ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[[ -x "$BIN" ]] || fail "BWA_MEM3 ($BIN) is not executable"

WORK="$(mktemp -d)"
fifo_pid=""
cleanup() {
    # A run that failed before it opened the FIFO leaves its writer waiting.
    [[ -z $fifo_pid ]] || kill "$fifo_pid" 2> /dev/null || true
    rm -rf "$WORK"
}
trap cleanup EXIT
cd "$WORK"

python3 - << 'PY'
import gzip
import random
import struct
import zlib

rnd = random.Random(1025)
L, BLOCK = 60000, 600
COMP = str.maketrans("ACGT", "TGCA")


def dna(n):
    return [rnd.choice("ACGT") for _ in range(n)]


def write_fa(path, contigs):
    with open(path, "w") as f:
        for name, seq in contigs:
            f.write(f">{name}\n{seq}\n")


ref = dna(L)
block = ref[1000 : 1000 + BLOCK]
for k in range(26):
    copy = list(block)
    for _ in range(rnd.randint(0, 3)):
        j = rnd.randrange(BLOCK)
        copy[j] = copy[j].translate(COMP)
    ref[2000 + k * 800 : 2000 + k * 800 + BLOCK] = copy
ref = "".join(ref)
write_fa("ref.fa", [("ref", ref)])

# An ALT contig: 4 kb of the primary with a transversion every 16 to 22 bases, so
# a read from it shares no 25-base seed with the primary.
alt, p = list(ref[40000:44000]), 9
while p < len(alt):
    alt[p] = alt[p].translate(COMP)
    p += rnd.randint(16, 22)
alt = "".join(alt)
write_fa("alt.fa", [("ref", ref), ("ref_alt", alt)])
with open("alt.fa.alt", "w") as f:
    f.write("ref_alt\t0\tref\t40001\t60\t4000M\t*\t0\t0\t*\t*\n")


def fragment(size, alt_every, n, bisulfite):
    src = alt if alt_every and n % alt_every == 0 else ref
    s = rnd.randint(0, len(src) - size)
    frag = src[s : s + size]
    return frag.replace("C", "T") if bisulfite else frag


def record(name, seq):
    return f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n"


def pairs(stem, n, length, lo, hi, alt_every=0, bisulfite=False):
    with open(f"{stem}_1.fq", "w") as a, open(f"{stem}_2.fq", "w") as b, open(f"{stem}_i.fq", "w") as il:
        for i in range(n):
            frag = fragment(rnd.randint(lo, hi), alt_every, i, bisulfite)
            r1 = record(f"{stem}{i}/1", frag[:length])
            r2 = record(f"{stem}{i}/2", frag[-length:].translate(COMP)[::-1])
            a.write(r1)
            b.write(r2)
            il.write(r1 + r2)
            if i % 7 == 3:  # unpaired reads, in the interleaved file only
                il.write(record(f"{stem}{i}u", frag[:length]))


def singles(stem, n, length, alt_every=0, bisulfite=False):
    with open(f"{stem}.fq", "w") as f:
        for i in range(n):
            f.write(record(f"{stem}{i}", fragment(length, alt_every, i, bisulfite)))


pairs("near", 6500, 100, 260, 340)  # 1.3 Mbp: two and a half batches of 500 kbp
pairs("far", 4000, 125, 650, 750)  # 1 Mbp: exactly two batches
singles("mid", 5000, 150)
singles("short", 9000, 70)
open("none.fq", "w").close()
for tag, bis in (("a", False), ("m", True)):
    pairs(tag + "near", 3000, 100, 260, 340, 5, bis)
    pairs(tag + "far", 2400, 125, 650, 750, 5, bis)
    singles(tag + "one", 2000, 150, 5, bis)


def bgzf(data):
    def block(b):
        c = zlib.compressobj(1, zlib.DEFLATED, -15)
        body = c.compress(b) + c.flush()
        head = b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", 25 + len(body))
        return head + body + struct.pack("<II", zlib.crc32(b), len(b))

    return b"".join(block(data[i : i + 20000]) for i in range(0, len(data), 20000)) + block(b"")


for name in ("near_1", "near_2", "far_1", "far_2", "mid"):
    data = open(name + ".fq", "rb").read()
    with open(name + ".gz", "wb") as gz, open(name + ".bgz", "wb") as bgz:
        gz.write(gzip.compress(data, 1))
        bgz.write(bgzf(data))
cat = "".join(open(f"{s}_1.fq").read() for s in ("near", "far")), "".join(open(f"{s}_2.fq").read() for s in ("near", "far"))
for i, text in enumerate(cat, 1):
    with open(f"joined_{i}.fq", "w") as f:
        f.write(text)
PY

cat > records.py << 'PY'
"""Split mem output into its header text and its records: SAM text, or a BAM's bytes."""
import gzip
import struct
import sys

out, records, header = sys.argv[1:4]
data = open(out, "rb").read()
if data[:2] == b"\x1f\x8b":
    data = gzip.decompress(data)
    assert data[:4] == b"BAM\1", "not a BAM"
    (n_text,) = struct.unpack_from("<i", data, 4)
    text, at = data[8 : 8 + n_text], 8 + n_text
    (n_ref,) = struct.unpack_from("<i", data, at)
    at += 4
    for _ in range(n_ref):
        (n_name,) = struct.unpack_from("<i", data, at)
        at += 8 + n_name
    data = data[at:]
else:
    at = 0
    while data[at : at + 1] == b"@":
        at = data.index(b"\n", at) + 1
    text, data = data[:at], data[at:]
open(records, "wb").write(data)
open(header, "wb").write(text.rstrip(b"\0"))
PY

"$BIN" index -t 4 ref.fa > index.log 2>&1 || fail "index ref.fa: $(tail -3 index.log)"
"$BIN" index -t 4 --meth alt.fa > index.log 2>&1 || fail "index --meth alt.fa: $(tail -3 index.log)"

K=500000

# align OUT ARGS...: run mem, writing OUT.rec (records), OUT.hdr and OUT.log.
align() {
    local out="$1"
    shift
    "$BIN" mem -K "$K" "$@" > "$out.out" 2> "$out.log" || {
        tail -5 "$out.log" >&2
        return 1
    }
    python3 records.py "$out.out" "$out.rec" "$out.hdr" && rm "$out.out"
}

# check MODE REF "OPTIONS" ROW...: compare a manifest of the rows with one run a
# row. A row is "ID,Read1File,Read2File"; a Read1File fifo:X is X through a FIFO.
check() {
    local mode="$1" ref="$2" threads k id r1 r2 pid
    local -a opts=() alone pids
    read -r -a opts <<< "$3"
    shift 3
    local list="$mode.csv" want_rg="$mode.want_rg"
    rm -f fifo
    mkfifo fifo
    echo "Lane,RGID,RGSM,Read1File,Read2File" > "$list"
    : > "$want_rg"
    for row in "$@"; do
        IFS=, read -r id r1 r2 <<< "$row"
        echo "1,$id,s_$id,${r1/fifo:*/fifo},$r2" >> "$list"
        printf '@RG\tID:%s\tSM:s_%s\n' "$id" "$id" >> "$want_rg"
    done
    awk '!seen[$0]++' "$want_rg" > "$want_rg.once"
    for threads in 1 4; do
        alone=()
        pids=()
        k=0
        for row in "$@"; do
            k=$((k + 1))
            IFS=, read -r id r1 r2 <<< "$row"
            local -a files=("${r1#fifo:}")
            [[ -z $r2 ]] || files+=("$r2")
            align "$mode.t$threads.row$k" -t "$threads" "${opts[@]}" -R "@RG\\tID:$id\\tSM:s_$id" "$ref" "${files[@]}" &
            pids+=("$!")
            alone+=("$mode.t$threads.row$k.rec")
            # At most 4 threads at a time.
            if [[ $threads -eq 4 || $((k % 4)) -eq 0 ]]; then
                for pid in "${pids[@]}"; do wait "$pid" || fail "$mode: a row's own run failed"; done
                pids=()
            fi
        done
        for pid in ${pids[@]+"${pids[@]}"}; do wait "$pid" || fail "$mode: a row's own run failed"; done
        for row in "$@"; do
            [[ $row != *fifo:* ]] || {
                r1="${row#*fifo:}"
                cat "${r1%,*}" > fifo &
                fifo_pid=$!
            }
        done
        align "$mode.t$threads.list" -t "$threads" "${opts[@]}" --fastq-list "$list" "$ref" \
            || fail "$mode: the --fastq-list run failed at -t $threads"
        wait
        fifo_pid=""
        cat "${alone[@]}" > "$mode.want"
        [[ -s "$mode.want" ]] || fail "$mode: the rows' own runs wrote no records"
        cmp "$mode.want" "$mode.t$threads.list.rec" >&2 \
            || fail "$mode: at -t $threads the manifest's records are not those of its rows run alone"
        cmp <(grep '^@RG' "$mode.t$threads.list.hdr") "$want_rg.once" >&2 \
            || fail "$mode: the header does not have each read group once, in order"
        cmp <(grep -v '^@[RP]G' "$mode.t$threads.list.hdr") <(grep -v '^@[RP]G' "$mode.t$threads.row1.hdr") >&2 \
            || fail "$mode: the rest of the header is not that of a row run alone"
    done
    echo "PASS: $mode: $# rows equal $# separate runs at -t 1 and -t 4"
}

ROWS=("near,near_1.fq,near_2.fq" "mid,mid.fq," "none,none.fq," "far,far_1.fq,far_2.fq" "short,fifo:short.fq," "far,mid2.fq,")
cp mid.fq mid2.fq # a file of its own, in a row that shares far's read group

# --- the fixture can show state carried from one row to the next -------------
align joined -t 4 --fast -R '@RG\tID:far\tSM:s_far' ref.fa joined_1.fq joined_2.fq || fail "joined run"
align alone -t 4 --fast -R '@RG\tID:far\tSM:s_far' ref.fa far_1.fq far_2.fq || fail "far run"
align bound -t 4 --fast --extend-mate-concordant=340 -R '@RG\tID:far\tSM:s_far' ref.fa far_1.fq far_2.fq || fail "bound run"
if cmp -s <(grep -a '^far' joined.rec) alone.rec; then
    fail "a row's records are the same after another row in one input; the fixture cannot show carried state"
fi
if cmp -s bound.rec alone.rec; then
    fail "the mate window does not change the records; the fixture cannot show a carried insert-size bound"
fi
echo "PASS: carried state would change this fixture's records"

check fast ref.fa "--fast" "${ROWS[@]}"
grep -q 'fast.csv:4: no reads in .none.fq' fast.t4.list.log || fail "fast: no warning that names the empty row"
[[ $(grep -c 'no reads in' fast.t4.list.log) -eq 1 ]] || fail "fast: a row that has reads is called empty"
[[ $(grep -c 'work_chunk_size: 500000, nseq: 4000$' fast.t4.row4.log) -eq 2 ]] \
    || fail "fast: the far row does not end on a batch boundary"
echo "PASS: the empty row is warned about, and a row ends exactly on a batch boundary"

REVERSED=()
for ((k = ${#ROWS[@]} - 1; k >= 0; --k)); do REVERSED+=("${ROWS[k]}"); done
check permuted ref.fa "--fast" "${REVERSED[@]}"

check smart ref.fa "-p --fast" near,near_i.fq, none,none.fq, far,far_i.fq, mid,mid.fq,
BWA_MEM3_COHORT_SLICE_ALL=1 check sliced ref.fa "--fast --cohort-slices 3" "${ROWS[@]:0:4}"
slices() { grep -c '(cohort slice)$' "$1.log" || true; }
[[ $(slices sliced.t4.list) -gt $(slices sliced.t4.row1) && $(slices sliced.t4.row1) -gt 0 ]] \
    || fail "sliced: the manifest's later rows were not read in slices"
check legacy ref.fa "--legacy-reader" "${ROWS[@]}"
check gz ref.fa "--fast" near,near_1.fq,near_2.fq mid,mid.gz, far,far_1.gz,far_2.gz short,short.fq,
export BWA_MEM3_BGZF_THREADS=2
check bgzf ref.fa "--fast -v 4" near,near_1.bgz,near_2.bgz mid,mid.bgz, far,far_1.bgz,far_2.bgz short,short.fq,
unset BWA_MEM3_BGZF_THREADS
grep -q 'bgzf_threads: 2 and 2 decode workers started' bgzf.t4.list.log || fail "bgzf: the first row started no decode workers"
check compat ref.fa "--compat=bwa-mem2" "${ROWS[@]:0:4}"
check bam0 ref.fa "--bam=0" "${ROWS[@]:0:4}"
# --bam=0 streams the last item of the run, not the last of every row: each of
# these rows is one short batch, so each is the end of its input.
for id in x y z; do head -400 mid.fq > "$id.fq"; done
printf 'RGID,Read1File\nx,x.fq\ny,y.fq\nz,z.fq\n' > stream.csv
BWA_MEM3_STREAM_OUTPUT=1 BWA_MEM3_STREAM_STATS=1 align stream -t 2 --bam=0 --fastq-list stream.csv ref.fa || fail "stream run"
[[ $(grep -c 'stream_output:' stream.log || true) -eq 1 ]] || fail "bam0: not just the last row's last item was streamed"
echo "PASS: --bam=0 streams the last item of the last row only"
check bam1 ref.fa "--bam=1 --fast -I 500,150,1000,50" "${ROWS[@]:0:4}"
# --insert-size-file: one distribution, from the near row, fixes pairing in both
# rows, as it does in each row's own run.
"$BIN" pestat -t 4 -o isf.tsv ref.fa near_1.fq near_2.fq 2> isf.log || {
    tail -5 isf.log >&2
    fail "pestat on the near row"
}
check isf ref.fa "--fast --insert-size-file isf.tsv" near,near_1.fq,near_2.fq far,far_1.fq,far_2.fq
align noisf -t 4 --fast -R '@RG\tID:far\tSM:s_far' ref.fa far_1.fq far_2.fq || fail "run without --insert-size-file"
! cmp -s noisf.rec isf.t4.row2.rec || fail "isf: --insert-size-file changes nothing in the far row"
check meth alt.fa "--meth" one,mone.fq, near,mnear_1.fq,mnear_2.fq far,mfar_1.fq,mfar_2.fq
check altproj alt.fa "--alt-project keep-alt" one,aone.fq, near,anear_1.fq,anear_2.fq far,afar_1.fq,afar_2.fq
align noproj -t 4 -R '@RG\tID:far\tSM:s_far' alt.fa afar_1.fq afar_2.fq || fail "run without --alt-project"
! cmp -s noproj.rec altproj.t4.row3.rec || fail "altproj: --alt-project changes nothing in the last row"

echo "PASS: fastq_list_identity.sh"
