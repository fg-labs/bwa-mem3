#!/usr/bin/env bash
# Whitespace inside FASTA sequence lines is not a base: `index` drops it before
# packing (#1005). A reference with a blank CRLF first sequence line, a space, a
# tab, trailing blanks and an N run split by a space must give an index, plain and
# --meth, byte-identical to the same reference written without those bytes, and
# the --meth seed FASTA kept by --keep-meth-fasta must be identical too (so it
# carries no whitespace and wraps at 100 bases). Both indexes load and align the
# same reads, including reads across every dropped byte. An index whose .amb
# holds a whitespace hole (what earlier builds wrote) is refused with the
# `index --force` repair.
# Env: BWA_MEM3 (required executable). Fixtures are generated in private scratch.
set -euo pipefail
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
[[ -n ${BWA_MEM3:-} ]] || fail 'BWA_MEM3 must be set'
case "$BWA_MEM3" in
    /*) BIN=$BWA_MEM3 ;;
    *) BIN="$PWD/$BWA_MEM3" ;;
esac
[[ -x $BIN ]] || fail 'BWA_MEM3 is not executable'
command -v python3 > /dev/null 2>&1 || fail 'python3 is required to generate the fixtures'
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
python3 - << 'PY'
import random
from pathlib import Path
rng = random.Random(1005)
a = ''.join(rng.choice('ACGT') for _ in range(1200))
b = ''.join(rng.choice('ACGT') for _ in range(900))
# chrW: a blank CRLF first sequence line (kseq keeps its lone '\r'), an N run
# split by a space at 400, a tab at 800 and a CRLF line end. chrX: 60-base lines,
# some with trailing blanks, and a line of only blanks.
w_clean = a[:400] + 'NNNNN' + a[405:]
w_ws = b'\r\n' + (a[:400] + 'NN NNN' + a[405:800] + '\t' + a[800:] + '\r\n').encode()
x_lines = [b[i:i + 60] for i in range(0, len(b), 60)]
x_ws = ''.join(line + (' \t' if i % 3 == 0 else '') + '\n' + (' \t \n' if i == 7 else '')
               for i, line in enumerate(x_lines))
Path('clean.fa').write_text('>chrW\n' + w_clean + '\n>chrX\n' + '\n'.join(x_lines) + '\n')
Path('ws.fa').write_bytes(b'>chrW\r\n' + w_ws + b'>chrX\n' + x_ws.encode())
# Reads across each dropped byte (chrW 400 and 800, chrX's first trailing blanks)
# and elsewhere, forward and reverse.
comp = str.maketrans('ACGTN', 'TGCAN')
with open('r.fq', 'w') as out:
    starts = [('W', w_clean, p) for p in (330, 350, 740, 760, 1000)] + \
             [('X', b, p) for p in (0, 20, 400, 700)]
    for i, (name, seq, p) in enumerate(starts):
        r = seq[p:p + 120]
        if i % 2:
            r = r.translate(comp)[::-1]
        out.write('@r%d_%s%d\n%s\n+\n%s\n' % (i, name, p, r, 'I' * len(r)))
PY
index() { "$BIN" index -t 1 "$@" > build.out 2> build.err || {
    cat build.err >&2
    fail "index $*"
}; }
records() { grep -v '^@PG' "$1" > "$2"; }

index -p clean clean.fa
index -p ws ws.fa
[[ $(sed -n 3p ws.ann) == '0 1200 1' ]] || fail "chrW indexed with the wrong length or holes: $(sed -n 3p ws.ann)"
[[ $(sed -n 2p ws.amb) == '400 5 N' ]] || fail "the N run split by a space is not one hole at 400: $(sed -n 2p ws.amb)"
for suffix in pac amb ann bwt.2bit.64; do
    cmp clean.$suffix ws.$suffix || fail "whitespace FASTA's .$suffix differs from the whitespace-free FASTA's"
done
"$BIN" mem -t 1 clean r.fq > clean.raw 2> clean.err || fail 'mem on the whitespace-free index'
"$BIN" mem -t 1 ws r.fq > ws.raw 2> ws.err || {
    tail -8 ws.err >&2
    fail 'the index of a FASTA with whitespace in sequence lines does not load'
}
records clean.raw clean.sam
records ws.raw ws.sam
cmp clean.sam ws.sam || fail 'mem records differ between the two indexes'
all_mapped() {
    local mapped
    mapped=$(grep -v '^@' "$1" | cut -f3 | grep -cv '^\*$' || true)
    [[ $mapped -eq 9 ]] || fail "$1: $mapped of 9 reads across and beside the dropped bytes mapped"
}
all_mapped ws.sam
echo 'PASS: whitespace in sequence lines is dropped; plain index byte-identical to the whitespace-free FASTA'

index --meth --keep-meth-fasta -p mclean clean.fa
index --meth --keep-meth-fasta -p mws ws.fa
for suffix in pac amb ann bwt.2bit.64 meth.pac meth.amb meth.ann meth.bwt.2bit.64 meth.fa; do
    cmp mclean.$suffix mws.$suffix || fail "--meth: whitespace FASTA's .$suffix differs from the whitespace-free FASTA's"
done
"$BIN" mem --meth -t 1 mclean r.fq > mclean.raw 2> mclean.err || fail 'mem --meth on the whitespace-free index'
"$BIN" mem --meth -t 1 mws r.fq > mws.raw 2> mws.err || {
    tail -8 mws.err >&2
    fail 'the --meth index of a FASTA with whitespace in sequence lines does not load'
}
records mclean.raw mclean.sam
records mws.raw mws.sam
cmp mclean.sam mws.sam || fail 'mem --meth records differ between the two indexes'
all_mapped mws.sam
echo 'PASS: --meth index and its kept seed FASTA byte-identical to the whitespace-free FASTA'

# What an earlier build wrote for a space inside a sequence line: a 1-base hole
# whose character is the space, which the .amb reader cannot parse.
mkdir old
for suffix in pac ann bwt.2bit.64; do cp clean.$suffix old/ref.$suffix; done
printf '%s 1\n400 1  \n' "$(head -n 1 clean.amb | cut -d' ' -f1-2)" > old/ref.amb
if "$BIN" mem -t 1 old/ref r.fq > old.sam 2> old.err; then fail 'loaded an .amb with a whitespace hole'; fi
grep -qF "rebuild it with \`bwa-mem3 index --force\` (add \`--meth\` for a \`--meth\` index)" old.err || {
    cat old.err >&2
    fail 'the .amb parse error omits the index --force repair'
}
echo 'PASS: an index with a whitespace hole is refused with the index --force repair'

# A NUL that starts a sequence is a hole like any other byte that is not a base,
# also when dropping a space is what puts it first.
printf '>n\n \0%s\n' "$(sed -n 2p clean.fa)" > nul.fa
index -p nul nul.fa
[[ $(sed -n 3p nul.ann) == '0 1201 2' ]] || fail "a leading NUL is not a hole of its own: $(sed -n 3p nul.ann)"
echo 'PASS: a NUL that starts a sequence is a hole'
echo 'PASS: index_fasta_whitespace'
