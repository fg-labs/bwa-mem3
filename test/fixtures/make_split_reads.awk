# test/fixtures/make_split_reads.awk
#
# Deterministic single-end reads whose middle block is entirely substituted,
# sliced from one contig of a FASTA reference. Used by the staged-extension
# regression to drive its second extension batch: the two exact halves of a read
# seed on the same diagonal and chain together, but the substituted block costs
# more than either half scores, so neither half's extension reaches the other.
# The staged extension defers the second half's seed, Pass 3 then keeps it, and
# the seed has to be extended in the second batch.
#
# Each read is a window of LEN bases with BLK bases in the middle rotated
# (A>C>G>T>A), at a position drawn from a Park-Miller generator. Its arithmetic
# is exact in awk's doubles, so the output is byte-identical across awk
# implementations.
#
# Usage:
#   awk -v NAME=<contig> -v SEED=<int> -v NREADS=<n> -v LEN=<bp> -v BLK=<bp> \
#       -f make_split_reads.awk ref.fa > reads.fq
function rnd() { X = (X * 16807) % 2147483647; return X / 2147483647 }
function rot(b) { return b == "A" ? "C" : b == "C" ? "G" : b == "G" ? "T" : "A" }
/^>/ { cur = substr($1, 2); next }
cur == NAME { seq = seq toupper($0) }
END {
    X = SEED + 0
    b0 = int((LEN - BLK) / 2)
    q = ""
    for (i = 1; i <= LEN; i++) q = q "I"
    for (k = 0; k < NREADS; k++) {
        off = int(rnd() * (length(seq) - LEN + 1))
        s = substr(seq, off + 1, LEN)
        o = substr(s, 1, b0)
        for (i = b0 + 1; i <= b0 + BLK; i++) o = o rot(substr(s, i, 1))
        o = o substr(s, b0 + BLK + 1)
        printf "@%s_split_%d\n%s\n+\n%s\n", NAME, k, o, q
    }
}
