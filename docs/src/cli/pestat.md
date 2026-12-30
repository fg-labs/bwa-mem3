# pestat

`bwa-mem3 pestat` estimates the paired-end **insert-size distribution** once,
from a sample of the whole input, and writes it to a small file that
[`mem --insert-size-file`](mem.md#--insert-size-file-file--insert-size-distribution-from-pestat)
uses for every batch. `pestat` is a bwa-mem3-specific command with no bwa or
bwa-mem2 counterpart, added for
[#888](https://github.com/fg-labs/bwa-mem3/issues/888) in
[#970](https://github.com/fg-labs/bwa-mem3/pull/970).

By default `mem`, like bwa and bwa-mem2, estimates the distribution separately
for each batch of reads (`-K`), from that batch alone. When the input is
ordered, for example by template coordinate, each batch covers different loci
and can get a different estimate, so proper-pair flags, pairing, mate rescue and
MAPQ then depend on `-K`, `-t` and the order of the input. `-I` avoids this but
describes only the FR orientation (its bounds default to the mean ± 4 standard
deviations unless given too) and needs the distribution to be known in advance.
`pestat` measures it with `mem`'s own estimator, over a sample drawn from the
whole input, and records all four orientations.

## Synopsis

```text
{{#include ../../_generated/cli/pestat.txt}}
```

## Common usage

Estimate from 100,000 pairs (the default), then align with the result:

```bash
bwa-mem3 pestat -t 16 -o insert-size.tsv ref.fa R1.fq.gz R2.fq.gz
bwa-mem3 mem -t 16 --insert-size-file insert-size.tsv ref.fa R1.fq.gz R2.fq.gz > out.sam
```

Sample a fraction of the pairs instead, with the pairs `samtools view -s 0.01`
would keep:

```bash
bwa-mem3 pestat -s 0.01 -o insert-size.tsv ref.fa R1.fq.gz R2.fq.gz
```

For a bisulfite or enzymatic methylation library aligned with `mem --meth`,
estimate with `--meth` too (same `MODE`), so the sample is aligned the way
`mem --meth` aligns it (see [Output](#output) for what `mem` checks):

```bash
bwa-mem3 pestat --meth -o insert-size.tsv ref.fa R1.fq.gz R2.fq.gz
bwa-mem3 mem --meth --insert-size-file insert-size.tsv ref.fa R1.fq.gz R2.fq.gz > out.sam
```

With the file, the distribution, and so the proper-pair bounds, the pairing and
the mate-rescue windows, no longer depend on `-K`, `-t` or input order. Where two
placements score the same, the one `mem` picks still follows the read's position
in the input by default; add [`--tie-break name`](mem.md) so that each read's
records do not depend on input order either. The records still come out in input
order, so reordering the reads reorders them.

## The sample

Pairs are chosen by a hash of the read name, the one `samtools view -s` uses:
`Wang(X31(name) ^ seed)` on the name after any `/1` or `/2` suffix is removed.
Under `-s` a pair is selected or not by its name alone; under `-n` pairs are
ranked by hash, then name, then R1's bases, then R2's, so pairs that share a
name are told apart by their bases. Either way the sample does not depend on the
order of the input, on `-t`, or on how the files are compressed. Like samtools,
the hash reads the name's bytes as the platform's `char`, so for a name with a
byte of `0x80` or above the selection follows the platform's `char` signedness,
as samtools' does (signed on x86-64 and Apple arm64, unsigned on Linux aarch64);
ASCII names, which sequencers write, select the same pairs everywhere.

- `-n INT` (the default, `-n 100000`) keeps the `INT` pairs with the lowest hash
  (ties broken by name, then R1's bases, then R2's), holding at most `INT`
  pairs in memory.
- `-s FLOAT` keeps a pair when `(hash & 0xffffff) / 0x1000000 < FLOAT`, which is
  the test `samtools view -s` applies. With `--seed 0` (the default) it keeps
  exactly the pairs `samtools view -s 0.FRAC` keeps. samtools replaces any other
  seed with the C library's `rand()` after `srand(seed)`, which differs between
  platforms; `pestat` uses a nonzero seed as given, so (for ASCII names) the same
  seed selects the same pairs on every platform, but not the pairs samtools
  selects.

Either way the whole sample is held in memory until the estimate is made: each
pair's name and both mates' bases (a few hundred bytes for a 2x150 pair) and,
once aligned, its alignment regions. The sample is aligned in slices of `mem`'s
batch size, which bounds only the aligner's working memory, so memory grows with
the sample: prefer `-n` to a large `-s` on a large input.

Taking the first pairs of the input instead would carry the same bias as a
single batch. The inputs are read once, in one pass, so stdin (`-`), a `<cmd`
producer or a URL works for either mate. That pass reads, decompresses and
hashes every pair on one thread whatever `-t` is (`-t` applies to aligning the
sample), and with `-n` it cannot stop early, since any later pair may hash lower;
on a large compressed input it can take longer than aligning the sample. The two files must list the same pairs
in the same order: a pair whose two names differ, or files with different
numbers of reads, is an error. So is SAM, BAM or CRAM input
([#1045](https://github.com/fg-labs/bwa-mem3/issues/1045)); to sample one, first
write its pairs to two files:

```bash
# add `samtools collate` first if the file is coordinate-sorted
samtools fastq -1 R1.fq.gz -2 R2.fq.gz -0 /dev/null -s /dev/null in.bam
```

The sampled pairs are sorted by hash, name, R1's bases and R2's bases, aligned with `mem`'s default
settings (with `--meth`, `mem --meth`'s: the `<idxbase>.meth` index, the read
conversion and the `--meth` scoring defaults), and passed to `mem`'s estimator
once. `pestat` takes no other scoring or seeding options; like `mem`'s per-batch
estimate, it counts only pairs whose two mates each have a clear best hit on the
same contig. Over every pair (`-s 1`) its estimate is the one `mem` at its
default settings reports for a single batch holding all of them, and `mem` with
that file writes the output of that single-batch run (the `@PG` line aside).
Both run the same estimator over the same alignments, so this holds on every
SIMD tier. The regression test checks it, comparing the mean and standard
deviation to 17 digits (`mem -v 5` prints them) as well as the output, on
generated 2x100 libraries: 12,000 pairs, 600 pairs holding a NUL byte, 60,000
pairs aligned in two slices, and 3,000 bisulfite pairs with `--meth`. CI runs it
on Linux x86-64 (AVX2, clang 19, a GitHub-hosted Ubuntu 24.04 runner); it also
passes on macOS arm64 (NEON, clang 21, an Apple M1 Max).

## Output

The file is tab-separated text, all four orientations, one row each. For
example, from `-n 2000` on a generated 12,000-pair library whose inserts are
near 300 bp in one half and 500 bp in the other:

```text
# bwa-mem3 pestat format 1
# version 0.19.0; sample n=2000 seed=0; pairs_read=12000; pairs_sampled=2000
mode	standard
orientation	low	high	avg	std	failed
FF	0	0	0	0	1
FR	1	1095	399.11700000000002	98.242360064281982	0
RF	0	0	0	0	1
RR	0	0	0	0	1
```

`low` and `high` are the proper-pair bounds, `avg` and `std` the mean and
standard deviation, and `failed` is `1` for an orientation `mem` does not use,
as `mem` reports them on its `[PE]` stderr lines: one with too few pairs to
estimate, whose other fields are `0`, or one with under 5% of the most common
orientation's pairs, whose other fields hold the estimate computed for it.
Either way they are not used. `avg` and `std` are written with 17 significant digits, so
`mem` reads back exactly the values the estimator computed.

The first line is exactly `# bwa-mem3 pestat format 1`; a later version is
refused rather than guessed at. The `mode` line is required, once, before the
column header. It records how the sample was aligned: `standard`, or after `--meth` the
chemistry and the scoring mode `pestat` aligned with, for example
`meth=emseq,scoring=genomic` (`--meth` or `--meth=emseq`) or
`meth=taps,scoring=neutral` (`--meth=taps` or `--meth=5base`, which is TAPS
chemistry). The scoring mode is `mem`'s `--meth-scoring`, whose default follows
the chemistry. `mem` refuses a `meth` file without `--meth`, and a `standard`
file with it. Under `--meth` it warns, and uses the file, when its own chemistry
or scoring mode (an explicit `--meth-scoring` included) is not the file's: both
decide how a conversion scores, so the pairs counted can differ slightly.
Nothing else about the alignment is recorded or compared: `pestat` aligns with
`mem`'s defaults, so a `mem` run that changes scoring or seeding options (`-A`,
`-B`, `-k`, `--meth-context`, …) pairs against an estimate made without them.
A file written by hand needs the line too (`mode` then `standard`, with a tab),
so that a `--meth` run cannot take a standard estimate unnoticed.

Lines starting with `#` after the first are provenance comments; the second
line records the version, the sample (`-s` with 17 significant digits, the
fraction exactly as used), the seed modulo 2^32, and the pairs read and
sampled. When FR was estimated, `pestat` also prints the equivalent FR-only
option to stderr:

```text
[M::main_pestat] equivalent FR-only option: -I 399.11700000000002,98.242360064281982,1095,1
```

`mem -I` with those values gives the same alignment records (the `@PG` command
line aside) as `--insert-size-file` with a file in which only FR is estimated,
the other options being equal: both set the same four numbers for FR and mark
the other orientations failed, and `mem` treats them alike from there on. That
is by construction, so it holds on every SIMD tier; the regression test checks
it on the generated 12,000-pair library (default settings and
`--compat=bwa-mem2`) and on the 3,000 bisulfite pairs (`--meth`).

A library of a single fragment length gives FR a standard deviation of 0. The
file records it and `mem --insert-size-file` accepts it, pairing every in-bounds
insert as at the mean (with one fragment length, `low`, `high` and the mean are
that length, so this is what any positive standard deviation gives). `-I` does
not take a standard deviation of 0, so `pestat` then prints no `-I` value, and
`mem --compat` refuses the file unless `--compat-allow-divergent`: bwa and
bwa-mem2 divide by the standard deviation, so their pair scores are not
numbers.

`pestat` exits 1 without writing the file when no pair is sampled or when no
orientation has enough uniquely mapped pairs to estimate. With any other number
of arguments than `<idxbase> <in1.fq> <in2.fq>` it prints the usage and an
`ERROR:` line saying how many it got.
A missing or unreadable index file is an error before the input is read, with
`BWA3_LOW_MEMORY=1` the seed index's `.tsa16` included, unless the index is
staged with [`bwa-mem3 shm`](shm.md) (without `--meth`): `pestat` then attaches
it as `mem` does, and needs no index file on disk. Whether an existing `.tsa16`
matches the index is checked by the loader, after the input is read.

## Flag reference

### `-n INT` — sample size

The number of pairs to sample, those with the lowest name hash: `1` to
`1073741823`, default `100000`. Not with `-s`.

### `-s FLOAT` — sample fraction

The fraction of pairs to sample, in `(0, 1]`, by the `samtools view -s` rule.
Not with `-n`.

### `--seed INT` — hash seed

XORed into the name hash before mixing; default `0`. Any integer from
`-2147483648` to `4294967295`, taken modulo 2^32 (so `-1` and `4294967295` are
the same seed). See [The sample](#the-sample) for how it relates to samtools'
seed.

### `--meth[=MODE]` — align as `mem --meth`

Aligns the sample as `mem --meth[=MODE]` does: against the `<idxbase>.meth`
seed index built by `bwa-mem3 index --meth` (an `<idxbase>` ending in `.meth`
names it directly), with R1 converted C→T and R2 G→A for seeding, and with the
`--meth` scoring defaults for `MODE` (`emseq`, the default, `taps` or `5base`).
The other `--meth` options take their defaults, and the file's `mode` line
records the chemistry and the scoring mode used (see [Output](#output)). A
missing seed index, or a legacy one from before the format changed, is reported
as `mem --meth` reports it. Use the file with `mem --meth --insert-size-file`.

### `-t INT` — threads

Threads for aligning the sample, `1` to the build's thread limit (the usage
prints it), default `1`. Reading and sampling the input runs on one thread
regardless (see [The sample](#the-sample)). The estimate does not depend on it.

### `-o FILE` — output

Write the file to `FILE` instead of stdout; `-` is stdout. Nothing is created or
opened until the estimate exists, and `FILE` is then written to a temporary file
in its directory and renamed over it, so a run that fails, even while writing (a
full disk, or a write past the file-size limit), leaves no `FILE` and an
existing `FILE` as it was, and removes the temporary file. The file gets the
mode an ordinary create gives (`0666` less the umask) or the replaced file's own
permission bits. Replacing by rename does not keep the old file's owner, group
or ACLs (the new file is the running user's), and another hard link to it keeps
the old contents. For a symlink, the file it points to (through every link) is
the one replaced, by a temporary file beside it, so the link stays a link.

Anything else is opened for writing as `mem -o` opens its output: a device such
as `/dev/null`, a FIFO, and a path in `/dev` or `/proc` (named directly or
reached through a symlink), such as `/dev/stdout`, which names an open file
rather than a place for one. A failed write can leave those partly written.

`FILE` is checked before the index loads, as the final write will see it, so a
path that cannot be written fails at once instead of after the estimate: an
empty name, a directory or a symlink to one, a symlink loop, a `FILE` (or a
symlink's target) whose directory is missing or not writable, also through a
dangling symlink, a path in `/dev` or `/proc` that names nothing (a closed
descriptor), and an existing `FILE` without write permission. An existing
`FILE` in a directory that does not allow the temporary file is refused rather
than truncated and rewritten in place. `pestat` does not replace a read-only
`FILE`, as `mem -o` and a shell redirect do not. Nor, as `mem -o` does not, does
it replace a file the run reads: an existing `FILE` that is a mate input (a mate
given as `-` included, when stdin is that file redirected in), the reference
FASTA named by `<idxbase>` or one of the index files (`.bwt.2bit.64`, `.ann`,
`.amb`, `.pac`, `.alt`, and `.tsa16`, which a run with `BWA3_LOW_MEMORY=1` reads;
under `--meth` the seed index's and the original reference's), directly or
through a symlink or hard link, is refused before the index loads, as is, for an
index staged with [`bwa-mem3 shm`](shm.md), the shared-memory segment it is
staged in (a file under `/dev/shm` on Linux; under `--meth`, the seed index's). The mates are
also compared by the files the reader opened, so a mate symlink that leads to
`FILE` only by then is refused after the input is read, leaving `FILE` as it was.

As for every other subcommand's output, `-o` assumes that nothing else modifies
`FILE` during the run.

---

**See also:**
[CLI Reference — mem](mem.md) ·
[CLI Reference — Overview](overview.md)
