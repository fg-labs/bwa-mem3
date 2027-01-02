# mem

`bwa-mem3 mem` aligns short DNA reads against an indexed reference genome using
the BWA-MEM algorithm. It accepts one or two FASTQ files (single-end or
paired-end), or a CSV list of them (`--fastq-list`), and writes alignments to
stdout in SAM or BAM format. It is the primary alignment subcommand; nearly all
bwa-mem3 usage flows through it.

## Synopsis

```text
{{#include ../../_generated/cli/mem.txt}}
```

## Common usage

Paired-end alignment, 16 threads, SAM to stdout:

```bash
bwa-mem3 mem -t 16 ref.fa R1.fq.gz R2.fq.gz > out.sam
```

Paired-end alignment, emit uncompressed BAM, pipe directly to `samtools sort`:

```bash
bwa-mem3 mem --bam -t 16 ref.fa R1.fq.gz R2.fq.gz \
  | samtools sort -@ 8 -o out.bam -
samtools index out.bam
```

Paired-end methylation alignment with a read group header:

```bash
bwa-mem3 mem --meth -t 16 \
  -R '@RG\tID:lib1\tSM:sample1\tPL:ILLUMINA' \
  ref.fa R1.fq.gz R2.fq.gz \
  | samtools sort -o out.bam -
```

Several lanes, each with its own read group, into one BAM (see
[`--fastq-list`](#--fastq-list-file--many-fastqs-each-with-its-own-read-group)):

```bash
bwa-mem3 mem --bam -t 16 -o out.bam --fastq-list fastq_list.csv ref.fa
```

## Flag reference

### Flags at a glance

Defaults are for a run without presets.
[`--fast`](#--fast--speed-preset-opt-in-not-byte-identical) and [`--meth`](#scoring)
change several of them, and `-A` scales the scoring ones. Each flag links to its
description, on this page or another. `--help` groups some flags differently.
"Same alignment records" means identical in the tests behind the linked
description, not proven for every input and CPU.

**Input / output**

| Flag | Description | Default |
|---|---|---|
| [`-o STR`](#-o-str--output-file) | output file | stdout |
| [`--bam[=N]`](#--bamn--emit-bam) | emit BAM; `N` is the compression level, 0 to 9 (bare `--bam` is 0) | off (SAM text) |
| [`--bam-threads INT`](../whats-different/features.md#--bam-threads-int--parallel-bgzf-compression) | BGZF compression threads for `--bam` | auto (from `-t` and the level) |
| [`--compat=TARGET`](#--compattarget--byte-identical-output-for-another-aligner) | match the output of `bwa-mem2` v2.2.1 or `bwa-mem` 0.7.19 | `off` |
| [`--compat-allow-divergent`](../whats-different/features.md#--compat-allow-divergent-force-a-bwa-mem3-lever-under---compat) | with `--compat`, warn about an incompatible option instead of stopping | off |
| [`-R STR`](#-r-str--read-group-header) | read group header line | none |
| [`--fastq-list FILE`](#--fastq-list-file--many-fastqs-each-with-its-own-read-group) | align the FASTQs a CSV lists, each row with its own read group | none |
| [`-H STR/FILE`](#-h-strfile--extra-header-lines) | extra header lines | none |
| [`-p`](#-p--smart-pairing) | interleaved paired-end input in one file | off |
| [`-5`](#-5--leftmost-coordinate-primary) | for a split alignment, make the leftmost segment primary | off |
| [`-q`](#-q--preserve-supplementary-mapq) | keep the MAPQ of supplementary alignments unmodified | off |
| [`-K INT`](#-k-int--fixed-batch-size) | input bases per batch, whatever `-t` is | 10,000,000 × `-t` |
| [`--chunk-cap INT`](#--chunk-cap-int--upper-bound-on-the-auto-scaled-batch-size) | upper bound on the automatic batch size | 0 (off) |
| [`--cohort-slices INT`](#read-inputs) | read the first batch in up to `INT` growing slices; same alignment records | 6 |
| [`--cohort-ramp-first INT`](#read-inputs) | bases in the first of those slices | 16000000 |
| [`--cohort-ramp-ratio FLOAT`](#how-values-are-parsed) | growth factor from one slice to the next | 1.6 |
| [`-v INT`](#-v-int--verbosity) | stderr verbosity | 3 |
| [`-a`](#-a--all-alignments) | output all alignments of single-end or unpaired reads | off |
| [`-C`](#-c--append-fastafastq-comment) | append the FASTA/FASTQ comment to each record | off |
| [`-V`](#-v--reference-header-in-xr-tag) | write the reference header in the `XR` tag | off |
| [`--md STR`](#--md-str--which-md-tag-to-write) | `MD` tag form: `full`, `short` or `none` | `full` |
| [`-Y`](#-y--soft-clip-supplementary-alignments) | soft-clip supplementary alignments | off |
| [`-M`](#-m--mark-shorter-split-hits-as-secondary) | mark shorter split hits as secondary | off |
| [`-j`](#-j--treat-alt-contigs-as-primary) | treat ALT contigs as primary (ignore the `.alt` file) | off |
| [`--alt-project MODE`](#--alt-project-mode--let-alt-haplotypes-decide-placement) | let ALT haplotypes decide placement: `primary` or `keep-alt` | off |
| [`--alt-project-exclude-bed FILE`](#--alt-project-exclude-bed-file--restrict-which-alt-alignments-lift) | `.alt` alignments that overlap this BED do not lift | none |
| [`--alt-project-min-gap INT`](#--alt-project-min-gap-int--experimental-cross-locus-ambiguity-guard) | score lead a lift needs over hits at other loci (experimental) | 0 (off) |

**Scoring**

| Flag | Description | Default |
|---|---|---|
| [`-A INT`](#scoring) | match score | 1 |
| [`-B INT`](#scoring) | mismatch penalty | 4 |
| [`-O INT[,INT]`](#scoring) | gap open penalties: deletion, insertion | 6,6 |
| [`-E INT[,INT]`](#scoring) | gap extension penalties: deletion, insertion | 1,1 |
| [`-L INT[,INT]`](#scoring) | clipping penalties: 5' end, 3' end | 5,5 |
| [`-U INT`](#scoring) | penalty for an unpaired read pair | 17 |
| [`-T INT`](#scoring) | minimum score to output | 30 |

**Paired-end**

| Flag | Description | Default |
|---|---|---|
| [`-I FLOAT[,FLOAT[,INT[,INT]]]`](#-i-floatfloatintint--insert-size-distribution) | insert size mean, standard deviation, maximum and minimum | inferred per batch |
| [`--insert-size-file FILE`](#--insert-size-file-file--insert-size-distribution-from-pestat) | insert-size distribution written by `pestat` | none |
| [`-m INT`](#-m-int--mate-rescue-rounds) | rounds of mate rescue per read | 50 |
| [`--rescue-kmer[=K]`](#--rescue-kmerk----rescue-band-int--banded-mate-rescue-opt-in-not-byte-identical) | band mate rescue around a K-mer match (bare: K = 6) | off |
| [`--rescue-band INT`](#--rescue-kmerk----rescue-band-int--banded-mate-rescue-opt-in-not-byte-identical) | half-width of that band, in bp | 50 |
| [`--rescue-skip[=true\|false]`](#--rescue-skip--drop-hopeless-mate-rescues-opt-in-not-byte-identical) | with `--rescue-kmer`, skip a rescue whose K-mer anchor is missing or too weak | off |
| [`--max-rescue-window INT`](#--max-rescue-window-int--skip-mate-rescue-over-long-windows-opt-in-not-byte-identical) | skip a mate rescue whose window is longer than `INT` bp | 0 (no cap) |
| [`-S`](#-s--skip-mate-rescue) | skip mate rescue | off |
| [`-P`](#-p--skip-pairing) | skip pairing | off |
| [`--hic`](#--hic--hi-c-preset) | Hi-C preset, the same as `-5SP` | off |

**Filtering and extension**

| Flag | Description | Default |
|---|---|---|
| [`-c INT`](#-c-int--skip-repetitive-seeds) | skip seeds with more than `INT` occurrences | 500 |
| [`-D FLOAT`](#-d-float--chain-length-fraction) | drop chains shorter than this fraction of the longest overlapping chain | 0.50 |
| [`-W INT`](#-w-int--minimum-seeded-bases) | drop chains with fewer seeded bases | 0 |
| [`--min-ext-len INT`](#--min-ext-len-int--skip-smith-waterman-extension-of-short-seeds) | do not extend seeds shorter than `INT` when the chain has a longer one | 0 (off) |
| [`--max-extend-chains INT`](#--max-extend-chains-int--cap-chains-extended-per-read) | extend only the top `INT` chains of a read | 0 (off) |
| [`--extend-tie-frac FLOAT`](../whats-different/equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture) | extend only chains with at least this fraction of the best chain's weight | 0 (off) |
| [`--extend-tie-floor INT`](../whats-different/equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture) | number of top chains exempt from `--extend-tie-frac` | 0 |
| [`--extend-csub`](../whats-different/equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture) | count chains dropped before extension as competitors in MAPQ | off |
| [`--extend-mate-concordant[=INT]`](#--extend-mate-concordant--retain-mate-concordant-chains-under-a-chain-cap) | keep chains that fit a mate chain when `--max-extend-chains` would drop them | off |
| [`--adaptive-band`](#--adaptive-band--adaptive-banded-smith-waterman-for-medium-length-reads) | start extension in a narrow band and widen it as needed | off |
| [`--no-adaptive-band`](#--no-adaptive-band--force-exact-extension-opt-out-of---adaptive-band) | extend at full width, also under `--fast` | off |
| [`--no-band-cert`](../whats-different/features.md#certified-adaptive-extension-band-default-on---no-band-cert-to-disable) | turn off the certified extension band; same alignment records | off (band on) |
| [`--keep-contained-ext`](#--keep-contained-ext--opt-out-of-the-contained-seed-extension-skip) | turn off the contained-seed extension skip; same alignment records | off (skip on) |
| [`--skip-contained-ext`](#--keep-contained-ext--opt-out-of-the-contained-seed-extension-skip) | deprecated; does nothing | off |
| [`--smem-dedup`](../whats-different/features.md#--smem-dedup-smem-deduplication) | drop identical exact-match seeds before chaining | off |
| [`--seed-order STR`](../whats-different/features.md#--seed-order-seed-reordering-before-chaining) | order of seeds before chaining | `off` |
| [`--dedup STR`](../whats-different/features.md#--dedup-extension-dp-job-deduplication) | reuse identical extension jobs: `off`, `on` or `auto`; same alignment records | `auto` |
| [`--dedup-reads STR`](../whats-different/features.md#--dedup-reads-whole-read-pair-memoization) | align identical read pairs once: `off`, `on` or `auto`; same alignment records | `auto` |
| [`--ks-dedup STR`](../whats-different/features.md#--ks-dedup-cross-read-sa-interval-deduplication) | look up repeated suffix-array intervals once: `off`, `on` or `auto`; same alignment records | `auto` |
| [`-h INT[,INT]`](#-h-intint--secondary-alignment-reporting) | most hits for which `XA` is written; the second value applies when any is on an ALT contig | 5,200 |
| [`-z FLOAT`](#-z-float--secondary-score-fraction) | score fraction of the best hit that `-h` counts from | 0.80 |
| [`-u`](#-u--emit-xb-instead-of-xa) | write `XB` instead of `XA` | off |

**Speed preset**

| Flag | Description | Default |
|---|---|---|
| [`--fast`](#--fast--speed-preset-opt-in-not-byte-identical) | preset of speed options; changes alignments | off |

**Methylation**

| Flag | Description | Default |
|---|---|---|
| [`--meth[=CHEM]`](#--meth--enable-bisulfite-alignment-mode) | bisulfite, EM-seq (`emseq`), TAPS (`taps`) or 5-base (`5base`) reads | off (bare: `emseq`) |
| [`--meth-scoring STR`](#--meth-scoring-collapsedgenomicneutral--bisulfitetaps-scoring-model) | scoring of converted bases: `collapsed`, `genomic` or `neutral` | `genomic`; `neutral` for `taps` and `5base` |
| [`--meth-mapq STR`](#--meth-mapq-conversion-blindscoring--methylation-independent-mapq) | `conversion-blind` or `scoring` | `conversion-blind` for `emseq` with `genomic`, else `scoring` |
| [`--meth-mapq-max-len INT`](#--meth-mapq-max-len-int--read-length-the-conversion-blind-mapq-applies-to) | longest read that `conversion-blind` applies to | 0 (every length) |
| [`--meth-context STR`](#--meth-context-allcpg--where-a-conversion-is-free) | where a conversion is free: `all` or `cpg` | `all` |
| [`--meth-tags SPEC`](#--meth-tags-spec--select-which-bismark-tags-are-emitted) | Bismark tags to write | `all` |
| [`--meth-seed-prune[=STR]`](../whats-different/features.md#--meth-seed-prune-bisulfite-seed-prune) | drop short repetitive seeds: `spec30`, `baseline` or `off` | `spec30` under `--meth` |
| [`--set-as-failed f\|r`](#--set-as-failed-fr--strand-qc-fail-flag) | mark one strand as QC-fail | none |
| [`--chimera-qc`](#--chimera-qc--opt-in-to-bwamethpy-style-chimera-heuristic) | chimera check in the style of bwameth.py | off |

**Threads and memory**

| Flag | Description | Default |
|---|---|---|
| [`-t INT`](#-t-int--number-of-threads) | number of threads, at most 256 | 1 |
| [`--huge-pages`](#--huge-pages--put-the-index-on-1-gb-huge-pages-linux-opt-in) | put the occurrence table on 1 GB pages (Linux) | off |
| [`--low-memory`](#--low-memory--the-smallest-memory-index-opt-in) | the smallest-memory index; needs a `.tsa16` file | off |
| [`--compact-occ`](#--compact-occ--hold-the-occurrence-checkpoints-in-half-the-memory-opt-in) | occurrence checkpoints in half the memory | off |

**Supplementary MAPQ and tie-breaking**

| Flag | Description | Default |
|---|---|---|
| [`--supp-rep-hard-cap INT`](#--supp-rep-hard-cap-int--cap-mapq-for-repetitive-supplementary-alignments) | MAPQ 0 for supplementary alignments with a seed this repetitive | 0 (off) |
| [`--proper-pair-from-emitted`](#--proper-pair-from-emitted--derive-flag-0x2-from-the-emitted-alignment) | set FLAG `0x2` from the alignment that is written | off |
| [`--tie-break STR`](#--tie-break-str--what-seeds-equal-score-tie-breaks) | what breaks ties between equal scores: `index` or `name` | `index` |

**Seeding and debug**

| Flag | Description | Default |
|---|---|---|
| [`-k INT`](#-k-int--minimum-seed-length) | minimum seed length | 19 |
| [`-w INT`](#-w-int--band-width) | band width | 100 |
| [`-d INT`](#-d-int--x-dropoff) | X-dropoff | 100 |
| [`-r FLOAT`](#-r-float--re-seeding-factor) | re-seed inside seeds longer than `-k` times this | 1.5 |
| [`-y INT`](#-y-int--third-round-seed-occurrence-threshold) | occurrence threshold of the third seeding round | 20 |
| [`--legacy-reader`](#--legacy-reader--use-the-legacy-input-reader) | use the older input reader | off |
| `--help` | print the option list and exit | — |

**Accepted, but not listed by `--help`**

| Flag | Description | Default |
|---|---|---|
| `-1` | single-threaded input and output | off |
| [`-f STR`](#-o-str--output-file) | the same as `-o` | stdout |
| `-x STR` | preset: `pacbio`, `pbref`, `ont2d` or `intractg` (prints a warning to use minimap2) | none |
| `-s INT` | re-seed inside a long seed only if it occurs at most `INT` times | 10 |
| `-G INT` | seeds this many bp apart or more are not chained | 10000 |
| `-N INT` | most chains to extend per read among those that overlap another chain | 1073741824 |
| `-X FLOAT` | overlap, as a fraction of the shorter, at which two hits or chains compete | 0.50 |
| `-Q INT` | alignment length above which MAPQ is scaled down | 50 |

### Input / output

#### Read inputs

`in1.fq` and `in2.fq` may be plain or gzip-compressed FASTQ/FASTA files, `-` for
stdin, a `<cmd` producer whose stdout is read, or an `http://` / `ftp://` URL.
A `<cmd` input runs `cmd` with the caller's permissions; wrappers that accept
untrusted file names should reject names whose first non-whitespace character
is `<`.

SAM, BAM and CRAM are not accepted as read input. `mem` stops on one with an
error that names the file and its format, and exits 1, with either reader
([#1045](https://github.com/fg-labs/bwa-mem3/issues/1045)). As with a malformed
record, SAM output already holds the header by then. Convert the file with
samtools and pipe the reads in, adding your other `mem` options (such as
`--meth`):

```bash
# paired reads; -p pairs neighbouring reads of the same name
samtools fastq in.bam | bwa-mem3 mem -p ref.fa - > out.sam
# paired reads in a coordinate-sorted file: bring mates together first
samtools collate -u -O in.bam | samtools fastq - | bwa-mem3 mem -p ref.fa - > out.sam
# single-end reads
samtools fastq in.bam | bwa-mem3 mem ref.fa - > out.sam
```

`samtools fastq` cannot read mapped SAM that has no header, and writes no reads;
put `samtools view -u -T ref.fa in.sam |` before it, with the reference the file
was aligned to.

SAM text is recognized by its first two lines, because a header line such as
`@RG\tID:x` can also be the name line of a FASTQ read called `RG`. A FASTQ or FASTA
file is never refused.

`mem` ends its `<cmd` producers when it finishes and when it exits on an input
error. Once a producer's stdout is closed and `mem` is done, or as soon as `mem`
exits on an input error, the command's main process
(the one `mem` started) has 100 ms to exit, then gets `SIGTERM` and another
100 ms. When it has exited, or that time is up, everything left in its process
group is killed, background jobs included. A command still writing when `mem`
exits on an input error is stopped there, normally without running what follows
the write. Put longer follow-up work in a separate step after `mem`. If `mem`
exits on an input error and the command has failed by itself, before `mem`
signals it, its exit status or the signal that ended it is reported after that
error.

This cleanup does not run if `mem` is ended by a signal, Ctrl-C (`SIGINT`),
`SIGTERM` and `SIGKILL` included, or aborts on an internal error. A producer runs
in its own process group, so Ctrl-C does not reach it either: one that is still
writing normally ends at its next write, because the pipe has no reader, but one
that writes nothing keeps running until it finishes or you end it. With two
producers, the second also holds the first one's pipe open, so the first can
stay blocked on a write until the second has ended.

`in1.fq` and `in2.fq` must hold the same number of reads. When one ends first,
`mem` stops with an error that names that file and the number of reads it
holds, such as `[bseq_read_fast] the 2nd file has fewer sequences: it holds
10 (paired files must hold the same number of reads)` (`the 1st file` when
`in1.fq` is the shorter one; `[bseq_read_orig]` with `--legacy-reader`), and
exits 1, on every target including both `--compat` targets. bwa 0.7.19 and
bwa-mem2 2.2.1 warn instead and exit 0 with the pairs read so far
([#983](https://github.com/fg-labs/bwa-mem3/pull/983), first proposed in
[#931](https://github.com/fg-labs/bwa-mem3/pull/931); see
[Equivalence](../whats-different/equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture)).
The output of such a run is incomplete, as after a malformed record: SAM
output keeps the records of earlier `-K` batches already written (how many
depends on how far the pipeline got), and `--bam` output is left truncated,
without its end-of-file block.

A `.gz` mate cut short is a decode error in that file, which zlib reports as
the end of the file. With `--legacy-reader` it is reported as a decode error,
not as the shorter file, when the reader reaches the cut before the other
file ends; when both mates are cut and end at the same record, the 1st file's
decode error is reported. The default reader decodes ahead of the record it
parses, so where the other file is intact but shorter it can report the cut
file's decode error where `--legacy-reader` reports the shorter file. With
either reader, the pair the cut falls in is not aligned. Paired files with
equal read counts that read without error, single-end input and `-p` give the
same output as before. Under `--legacy-reader`, paired `.gz` mates that are
both cut now stop with the decode error before the batch that reaches the cut
is aligned; a batch that filled up before the cut is still aligned. Before,
that happened only when a cut left a
[malformed record](../whats-different/equivalence.md#malformed-reads-input);
otherwise the pairs read so far were written and the run then failed at close.

Input errors give a record number, counted from 0 in that file, not in the
batch. For a malformed record it is the failing record. For a decode error
it is the record being read when the decoder reported the error. The default
reader, which decodes in large reads, names the record its parser had
reached, which can be many records before the cut. With two input files,
`--legacy-reader` names the record the cut falls in. With one, it does so only
when the cut leaves a
[malformed record](../whats-different/equivalence.md#malformed-reads-input); any
other cut, such as one between two records, is reported when the file is closed,
without a record number.

Before the index is loaded, each input named as a file is checked with
`stat()`. If the check confirms a missing path (`ENOENT` or `ENOTDIR`), or
finds a directory, `mem` exits with status 1 and reports `fail to open file`
for the first input or `failed to open file` for the second. For a missing
path that is the same error as before, only earlier. Other metadata errors
are left to the existing open/read path after the load: for example,
`EOVERFLOW` can mean an inode number does not fit in `struct stat` even
though the file can still be opened and read. A non-searchable parent
(`EACCES`) or an overlong name is also diagnosed after the load, not by
preflight.
A mistyped path then fails at once rather than after a multi-gigabyte index
load. The check opens nothing. `-`, `<cmd`, URLs, and the second input under
`-p` (which ignores it) are not checked. A file that exists but cannot be
opened (for example, no read permission) is still reported after the load.

With the default reader, when every input is a local file or `-` (stdin), the
inputs are opened and the first slice of reads is parsed on a separate thread
while the index loads, so that work no longer waits for the load. On an x86-64
host that caps the index load at 8 workers (all but AMD Zen 3; the cap holds
whatever `-t` is) a ninth busy thread slows the load by more than the read
saves, so there the thread opens the inputs during the load but reads the first
slice once the load is over, while the pipeline is set up. On every host it
does the same when the index is staged in shared memory (`bwa-mem3 shm`): the
attach takes next to no time, so there is no load for the read to overlap.
`BWA_MEM3_PREREAD_HOLD=1` holds the read until the load is over on any host,
and `0` reads during the load; any other non-empty value is reported on stderr
(`WARNING: BWA_MEM3_PREREAD_HOLD='…' is not 0 or 1; ignoring it and using N`)
and the default kept. Output is the same either way (see
[Performance](../whats-different/performance.md#first-input-slice-read-after-the-index-load-on-x86-64)). This
read-ahead is not used with `--legacy-reader`, `--profile` or `--huge-pages`,
when an input is a `<cmd` producer or a URL, or if the thread cannot be
started; the inputs are then opened after the load, as in bwa-mem2. Alignment
output is unchanged. Errors from reading the first slice (a malformed record,
mates with different read counts) are printed at the same point, and with the
same exit status, as in a run without the read-ahead. With the read-ahead:

- A local input is opened when the load starts, and the first bytes of stdin
  or a FIFO are read then to detect the format. When the read is not held for
  the load, stdin or a FIFO may be read up to one slice, even if the load then
  fails.
- When it is read during the load, the first slice is held in memory while the
  index loads: about 16 Mbases
  by default (`--cohort-ramp-first`; a slice ends at the first record boundary
  at or past that request), or a whole batch when cohort slicing is off (`-p`,
  `--cohort-slices 0`).

The first batch is read as a ramp of growing slices so that alignment starts on
the first slice while the rest is read. For paired-end input the slices are
aligned as they arrive, but their records are built once the whole batch is in,
because the insert-size estimate is made from the whole batch. Single-end input
has no such step, so each slice is aligned and written as a batch of its own:
its records leave as they are built, and its alignments are not held in memory
until the batch is complete. The reads are the same and reach the output in the
same order either way. One consequence for a run that fails: when a later slice
of the first batch holds a malformed record (or a read or decode error), `mem`
still exits with status 1, but for single-end input the records of the slices
written before it can already be in the output. Before single-end slices were
written as batches of their own, such a run left only the SAM header, as
paired-end input still does
([#864](https://github.com/fg-labs/bwa-mem3/pull/864)).

A malformed record (or a read or decode error) in a later batch, a failed
write of the output, mates with different names, and the other errors the
alignment threads report also exit with status 1 and print their message on
stderr, under `--legacy-reader` too. Such an error is raised while other
threads still align, so `mem` flushes the output written so far, prints the
one message as the last line on stderr and ends, without the exit-time
clean-up those threads could still be using. It still ends any `<cmd` producer
as described [above](#read-inputs), and reports one that had failed by itself
on a line after the message. The exception is an ordinary write to a pipe
whose reader has gone, before any such error: `SIGPIPE` ends `mem` at that
write, with no message and no exit status of 1, unless whatever started `mem`
ignores that signal. The flush comes first, so a reader of stdout that has
stopped reading holds back the message as well as the exit. SAM text written
to stdout or to `-o` keeps the records of the batches already written, and
ends on a whole record unless a write of that output fails, the final flush
included. Output written through htslib (`--bam`, and `--meth` in SAM or BAM
form) is not flushed: it can be empty, or truncated with no BGZF end-of-file
marker, as it was before. Statistics that a measurement variable prints at
exit (`BWA3_CHAIN_STATS` and the others documented as printed at exit) are not
printed by such a run. A failed internal check, which most allocation failures
are, still aborts with status 134, as before. Before, with more than one
thread, a malformed record in a later batch could abort the run instead, with
`mutex lock failed: Invalid argument` and exit status 134: it did on 28 of 30
runs of 8,000 pairs at `-t 4` whose stdout was read 0.2 s late, on an Apple M1
Max (macOS, whose C++ library aborts on a destroyed mutex; GCC's, the usual
one on Linux, does not). Mates with different names in a later batch printed
one message per thread that found them, and the SAM text could end partway
through a record ([#991](https://github.com/fg-labs/bwa-mem3/pull/991)).

Because the check runs earlier, which error appears first can differ from
bwa-mem2 ([#645](https://github.com/fg-labs/bwa-mem3/pull/645)):

- A confirmed missing input or directory is reported before an index error,
  including a missing `--meth` seed index. Other metadata or open/read errors
  do not take precedence over an index error.
- If the first input exists but cannot be opened and the second is missing, the
  second is reported first.
- An input confirmed missing before the index load is rejected, even if it is
  created while the index loads.
- The check only looks at the path, so a local input that changes after the
  check is handled by the real open, which runs as the index load starts (after
  it without the read-ahead): a removed input fails there, and a replaced one is
  read as it is at that open.
- A directory input now gets `fail to open file` (`failed to open file` in the
  second input position) before the load. It used to fail after the load with
  the reader's error: `read failed`, or `[gzread] Is a directory` under
  `--legacy-reader`.

#### `-o STR` — output file

Write output to `STR` instead of stdout. Honored for SAM, `--bam` and `--meth`
output; the path is opened lazily so BAM mode can hand it to htslib instead of
truncating it as a SAM-text file. `-o -` writes to stdout in every output
format, `--compat` included; bwa 0.7.19 and bwa-mem2 instead create a file
named `-` for SAM output ([#1010](https://github.com/fg-labs/bwa-mem3/pull/1010)).
To write a file named `-`, give a path to it, such as `-o ./-`. Stdout
redirection (`>`) remains an alternative.

`mem` exits 1 before loading the index, without writing anything, if `STR`
is an existing regular file that is also the reference FASTA or a read file
named on the command line (including a second read file that `-p` ignores),
or an [`--insert-size-file`](#--insert-size-file-file--insert-size-distribution-from-pestat)
(every one given, not only the last, which is the one used), directly or
through a symlink or hard link: a typo such as `-o $R1` would otherwise replace
that file with the output. The index components and the `-H` file are not
checked, nor is `-o -`, which names stdout in every output format.

#### `--bam[=N]` — emit BAM

Emit BAM instead of SAM. `N` controls BGZF compression: `0` (default when
`--bam` is used without `=`) writes uncompressed BAM, which costs almost no
CPU and is the recommended mode for piping to `samtools sort`. Values `1`–`9`
select increasing BGZF deflate levels; use `--bam=6` or `--bam=9` only when
writing directly to final storage without a downstream sort step.
`N` must be a complete integer in `0..9`; an empty `--bam=` is the same as
`--bam`.
Uncompressed BAM, like SAM, is not synced to disk when the run ends;
compressed BAM is (see [Output → Output format](../user-guide/output.md#output-format)).

For compressed output (`--bam=1..9`) the BGZF deflate is parallelized across a
thread pool sized by `--bam-threads`, which defaults to `max(2, -t/8)` at
`--bam=1..3` and `max(4, -t/4)` at `--bam=4..9` (integer division; 0 at
`--bam=0`); this keeps serial compression from being the throughput bottleneck on
the measured workloads (the benefit is workload- and platform-dependent — the
feature notes record the benchmark's workload, host, architecture, and SIMD tier).
The decoded
alignment records and the compressed record bytes stay byte-identical to the
single-threaded path (with identical batching), after excluding the `@PG CL:`
line, which records the `--bam-threads` value and so differs between a serial and
an explicit-thread invocation. Pass `--bam-threads 0` to force the
old serial deflate; doing so at a compressing level prints a one-line stderr
warning (emitted once, from the resolved settings, and not at all when a later
`--bam=0` overrides an earlier compressed level).

> **Tip — Prefer --bam for production pipelines**
>
> Uncompressed BAM (`--bam` or `--bam=0`) eliminates the text-formatting cost on
> the aligner side and the text-parse cost on the `samtools sort` side. For any
> pipeline that immediately sorts or processes the output, this is faster than
> SAM at no quality cost.

#### `--compat=TARGET` — byte-identical output for another aligner

Off by default. With `--compat=bwa-mem2` or `--compat=bwa-mem`, alignment records
are byte-identical to bwa-mem2 v2.2.1 or bwa 0.7.19 when both runs use the same
`-t` and `-K`. The `@PG` header line still differs, and records can differ in
[some cases](mem-compat.md#compat-exceptions). This was measured on the datasets and
hosts listed in [Equivalence](../whats-different/equivalence.md#byte-identical-output---compat);
it is not a guarantee for every input and CPU. Neither target can be combined with
`--fast` or `--meth`. [`mem --compat`](mem-compat.md) lists what each target
changes, and the options it refuses unless you add `--compat-allow-divergent`.

#### `-R STR` — read group header

Injects a `@RG` header line and tags every alignment with `RG:Z:<ID>`. The
value is a tab-separated `@RG` line with literal `\t` escapes, for example:

```bash
-R '@RG\tID:run1\tSM:HG001\tPL:ILLUMINA\tLB:lib1'
```

For several FASTQs with a read group each, use
[`--fastq-list`](#--fastq-list-file--many-fastqs-each-with-its-own-read-group).

The line must carry a non-empty `ID:` (at most 255 characters); a missing or
empty one is an error (bwa 0.7.19 and bwa-mem2 v2.2.1 accept an empty `ID:` and
write no `RG:Z`). Only the first `ID:` is checked, the one that becomes `RG:Z`:
an `-R` value holding further `@RG` lines after a `\n` is written to the header
as given.

bwa-mem3 escapes any literal tab characters inside `-R` values before writing
them to the `@PG CL:` field, preventing header corruption (fix for issue #45).

#### `--fastq-list FILE` — many FASTQs, each with its own read group

Aligns every FASTQ (or pair) that the CSV file `FILE` lists, in order, into one
output, giving each row its own read group:

```bash
bwa-mem3 mem -t 16 --bam -o out.bam --fastq-list fastq_list.csv ref.fa
```

The first line names the columns, in any order. A DRAGEN-style list works as it
is:

```text
RGID,RGSM,RGLB,Lane,Read1File,Read2File
run1.1,HG001,lib1,1,s1_L001_R1.fq.gz,s1_L001_R2.fq.gz
run1.2,HG001,lib1,2,s1_L002_R1.fq.gz,s1_L002_R2.fq.gz
```

So does one with the whole `@RG` line in a `ReadGroup` column, written as for
`-R`:

```text
ReadGroup,Read1File,Read2File
@RG\tID:run1.1\tSM:HG001,s1_L001_R1.fq.gz,s1_L001_R2.fq.gz
@RG\tID:run1.2\tSM:HG001,s1_L002_R1.fq.gz,s1_L002_R2.fq.gz
```

| Column | Meaning |
|---|---|
| `Read1File` | The reads, or the first reads of the pairs. Required. |
| `Read2File` | The second reads. Leave the cell empty, or the column out, for single-end reads (or interleaved pairs, with `-p`). Rows of both kinds can be mixed. |
| `ReadGroup` | The `@RG` line, as one line with `\t` between its tags and no other backslash. |
| `RGID`, `RGSM`, … | One tag of the `@RG` line each: `RG` and the tag's two characters. Use either these, with `RGID` required, or `ReadGroup`. Values are taken literally; an empty cell leaves the tag out. |

Put a cell that holds a comma, such as a `ReadGroup` with one in its `DS:` tag, in
double quotes, with `""` for a quote inside it. Blanks around an unquoted cell are
dropped.

Any other column, such as `Lane`, is ignored, but an unknown name that starts
with `Read` or `RG` is an error, since it is probably a typo. Columns describe
the input only: they never set an alignment option, so every row is aligned with
the options on the command line.

**Records.** A row's records are exactly those of `mem -R` on that row alone, with
the same options, and the rows' records follow each other in the order of the
file. Nothing carries over from one row to the next: insert sizes are estimated,
and batches cut, within a row. As in separate runs, the batch size depends on
`-t` unless `-K` is given. Read names should be distinct across rows: SAM takes
records with the same name for one template, whatever their read group, and `mem`
does not check this.

**Header.** The header has each read group once, in order of first appearance.
Rows may share a read group if it is written the same way in each; one `ID`
written two ways is an error. Several samples (`SM`) in one file are allowed. The
`@PG` line has the command line, which names `FILE` but not the FASTQs. At the
default verbosity (`-v 3`), stderr has one line per row with its files, and one
with the number of samples.

**Paths** are relative to the working directory, not to `FILE`. A cell must name a
file, which can be a FIFO: `-`, `<cmd` and URLs are errors, and so is `<(...)`,
which the shell expands only on the command line. `FILE` itself can be a FIFO or
`<(...)`.

Before the index is loaded, `mem` checks that every file exists and can be read,
and names the line of the first one that can't. These are errors too:

- FASTQs on the command line, `-R`, or a second `--fastq-list`;
- `-p` with a row that has a `Read2File`;
- an `-H` `@RG` line with the `ID` of a row;
- one file or FIFO named twice, including through a link;
- an `-o` file that is one of the inputs or `FILE`.

The files' contents are read only when their row is reached. A malformed record,
a damaged `.gz` file, mates with different names, two files with different
numbers of reads, or (without `--legacy-reader`) a bzip2, xz or zstd file stops
the run there with exit status 1 and an error that names the row, and the output
may already hold records of earlier rows. A row with no reads gives a warning and keeps its read
group in the header. As for a file on the command line, everything before the
first `@` or `>` is skipped, so a file with neither is a row with no reads, and
other text that has one may be read as records.

#### `-H STR/FILE` — extra header lines

If `STR` begins with `@`, it is injected verbatim as a header line. Otherwise
`STR` is treated as a path and every line of the file that starts with `@` is
injected; other lines are dropped silently, as from the index's sidecar. Unlike
the sidecar loader, this reader does not skip a UTF-8 byte-order mark or warn
about a line that starts with `@` only after leading blanks: such a line is
dropped like any other. Useful for adding `@CO` comments or custom `@RG` / `@PG`
entries. A path that cannot be opened, an empty one (`-H ''`) or a directory
included, is an error: `mem` prints
`[E::main_mem] -H <path>: cannot open: <reason>` and exits 1 before loading the
index, under `--compat` too, and `--compat-allow-divergent` does
not relax it. bwa 0.7.19 skips such a path without a message and exits 0,
leaving its header lines out of the output, and bwa-mem2 v2.2.1 does the same
(by inspection of its source, not run)
([#1015](https://github.com/fg-labs/bwa-mem3/pull/1015)).

Two read-side differences from both targets are older. A file that opens but
then fails to read exits 1 with `error reading -H header stream`
([#464](https://github.com/fg-labs/bwa-mem3/pull/464)), where bwa and bwa-mem2
keep the lines read before the error and exit 0. A last line without a
trailing newline is read like any other, where bwa and bwa-mem2 fail an
assertion and abort (bwa 0.7.19 exits 134). Both targets' behaviour after a
read error, and bwa-mem2's assertion, are by inspection of their source, not
run.

Without `--meth`, as in bwa, `-H` `@SQ` records replace the index's `@SQ` block (and the
`<prefix>.hdr` / `<baseprefix>.dict` sidecar is then ignored), verbatim and in
the order given. At most one `@HD` is written, always as the first line: the
first one in `-H`, else the `<prefix>.hdr`'s, else the default, which
`--compat=bwa-mem2` suppresses (that target then writes no `@HD`). The `@HD` of a
`<baseprefix>.dict` is not used: it describes the dictionary, not these reads
([#1043](https://github.com/fg-labs/bwa-mem3/pull/1043)). SAM requires
`@RG` and `@PG` IDs to be unique, so a sidecar `@RG` or `@PG` whose type and
`ID` an `-R`/`-H` record also declares is dropped and only the user's record is
written; the sidecar's other records are kept, in order. Native `--meth` instead
generates its dictionary from the original reference and uses the sidecar only
to enrich matching `@SQ` lines with identity tags; `-H` does not replace that
dictionary and conflicting user `@SQ` entries are rejected. With
`--alt-project primary`, ALT `@SQ` entries are omitted, including user-supplied
ones. See [methylation header construction](../methylation/post-processing.md#sq-headers-come-from-the-original-reference).
SAM text
and `--bam` get the same header, except that each run's `@PG` line records its
own command line. A `--bam` record refers to its contig by position in the
header's `@SQ` list, so `--bam` maps each contig by name onto the `@SQ` block
and fails at startup, naming the contig, if an index contig retained by the mode
has no `@SQ` record there or its record's `LN` is not the contig's length.

#### `-p` — smart pairing

Reads interleaved paired-end data from a single FASTQ file (`in1.fq`) rather
than two separate files. The second positional argument (`in2.fq`) is ignored.
With [`--fastq-list`](#--fastq-list-file--many-fastqs-each-with-its-own-read-group)
it applies to every row, and none may have a `Read2File`.
Reads are paired from the start of the input, left to right: a read pairs with
the read after it when both have the same name (a trailing `/<digit>` dropped
from a name longer than two bytes, so `/1` and `/2` stay distinct names)
and the first is not already the second read of a pair. A read left without a
mate next to it is aligned as single-end. So of three adjacent reads of one
name the first two are a pair and the third is single-end, and four make two
pairs. Each pair or single read is one template, and a batch always holds
whole templates: it ends after the first template that brings it to the batch
size, at any `-K`, so unpaired reads in the input never split a pair across
two batches and a read is paired the same way whatever the batch size.
Input with only pairs is batched exactly as without this rule.

bwa and bwa-mem2 cut a `-p` batch at an even read count instead, which splits
pairs after an unpaired read; this fix applies under `--compat` too. What it
changes in the output is described in
[Correctness fixes](../whats-different/correctness.md#-p-split-a-pair-at-a-batch-boundary-after-an-unpaired-read-pr-971).

On input that mixes pairs and unpaired reads, the
[default tie-breaks](#--tie-break-str--what-seeds-equal-score-tie-breaks) use a
template's position in the input, so the batch size changes the output only
through the per-batch insert-size estimate, which `-I` fixes. Under `--compat`
they use bwa's per-batch numbering instead, which the batch size does change.

#### `-5` — leftmost-coordinate primary

For split alignments, designates the alignment with the smallest genomic
coordinate as primary, rather than the longest alignment. Useful for some
downstream tools that expect the leftmost alignment to be primary.

#### `-q` — preserve supplementary MAPQ

By default, bwa-mem3 may downgrade the MAPQ of supplementary alignments.
`-q` suppresses that adjustment.

#### `-K INT` — fixed batch size

Sets the per-batch **target** to `INT` input bases regardless of the number of
threads. **Recommended whenever reproducibility or bwa/bwa-mem2 comparison
matters.**

`INT` is a target rather than a hard delivered-base limit: the reader stops at
the first whole record on or past `INT`, so a batch delivers slightly more than
`INT` bases (never a partial record, and never a split read pair). This is the
same behaviour as `bwa` and `bwa-mem2`, and it is what makes the batch boundary
reproducible — for a given input and `INT`, the boundary always falls on the same
record. The exception to "the same behaviour" is [`-p`](#-p--smart-pairing)
on input that holds unpaired reads, where bwa-mem3 stops after a whole pair or
single read and the upstreams stop at an even read count (see
[Correctness fixes](../whats-different/correctness.md#-p-split-a-pair-at-a-batch-boundary-after-an-unpaired-read-pr-971));
the boundary is still fixed by the input and `INT`. `INT` must be in
`0..2147483647`; `0` keeps the automatic batch size.

Without `-K` the batch size is `chunk_size × -t` (10,000,000 × `-t` by default),
so it moves with the thread count. That is not merely a scheduling detail:
`mem_pestat` estimates the paired-end insert-size distribution from whichever
reads land in a batch, and the resulting bounds feed pairing, mate rescue and
MAPQ. Two runs over the same input at different `-t` can therefore disagree on a
small number of records. `bwa` and `bwa-mem2` compute the batch size with the
same formula and have the same property — `-K` exists in all three to pin it.

Fix `-K` to the same value on both sides and the output becomes independent of
`-t`. `-K` always wins: it is never overridden by `--chunk-cap` or `--fast`.

#### `--chunk-cap INT` — upper bound on the auto-scaled batch size

Caps the default `chunk_size × -t` batch **target** at `INT` bases. As with `-K`,
`INT` bounds the target the reader aims for, not the bases it delivers — the
final record is always read whole. `0` (the default) disables the cap, so out of
the box bwa-mem3 batches **exactly** like `bwa` and `bwa-mem2` at any `-t`.

Capping keeps the read/compute/write pipeline overlapped at very high `-t`,
where a single batch would otherwise be enormous (10M × 192 ≈ 1.9 Gbase) and the
input would be only three or four batches — the first batch's read and the last
batch's write then overlap nothing. On a 64-core host that fill/drain cost was
measured at roughly 1.6 s of a 26 s alignment.

> **Note:** that 1.6 s / 26 s figure predates the read-arena lifetime rework and
> has not been re-measured against the current implementation. Treat it as an
> indication of the effect's scale, not as a current number.

It is **opt-in because it re-partitions the input**, and by the `mem_pestat`
mechanism described under `-K` that changes output. A capped run is not
byte-identical to `bwa`/`bwa-mem2` at the same `-t`, and bwa-mem3 prints a
warning to stderr when the cap actually engages. `--fast` implies
`--chunk-cap 256000000` (`--fast` already does not promise byte-identical
output). If you want a bounded batch *and* reproducibility, use `-K` instead.

The value must be a plain non-negative base count — no `K`/`M`/`G` suffix.
`--chunk-cap 100M` is rejected with an error rather than accepted and silently
read as `0` (that is, as no cap at all).

For cap sweeps, `BWA_MEM3_CHUNK_CAP` overrides all of the above, including
`--fast`'s implied cap; setting it to `0` switches an explicit `--chunk-cap`
back off. An empty value is ignored, and a malformed one is reported on stderr
and ignored rather than being read as `0`. `-K` still wins over it — a fixed
batch size is never capped.

Precedence, highest first:

| Setting | Effect |
|---|---|
| `-K INT` | pins the batch target; never capped |
| `BWA_MEM3_CHUNK_CAP` | overrides the cap from either source below (`0` = off) |
| `--chunk-cap INT` | caps the auto-scaled batch (`0` = off) |
| `--fast` | implies `--chunk-cap 256000000` |
| *(default)* | no cap — identical batching to `bwa`/`bwa-mem2` |

#### `-v INT` — verbosity

Controls stderr diagnostic output: `1` = errors only, `2` = warnings,
`3` = informational messages (default), `4+` = debugging. `INT` must be in
`0..2147483647`.
At `-v 1` the [transparent huge page warning](#transparent-huge-page-fallback-warning-linux)
is also suppressed; at `-v 4` each of its samples is logged as a `[D::]` line.
The `-v 4` global-alignment trace (`* Global bandwidth` and the reference and query lines)
appears only for regions whose CIGAR runs the banded DP: a region emitted ungapped without it
(a band of 0, or a certified diagonal) prints none.

At `-v 4` and above, `[M::load_index] phases (s):` reports wall seconds for
the disk-load or shared-memory-attach phases, their total, and their worker
limits. `[M::main_mem] wall (s):` splits the run into setup, index load,
pre-pipeline, pipeline and teardown time, ending just before `main_mem`
returns. These reports are absent at the default verbosity. They measure
elapsed time, not summed worker CPU time.

#### `-a` — all alignments

Output all alignments for single-end or unpaired paired-end reads, including
secondary alignments. Equivalent to enabling secondary-alignment reporting.

#### `-C` — append FASTA/FASTQ comment

Appends the comment field from the FASTA/FASTQ header to the SAM output as
an additional column. Useful when the comment carries barcodes or UMIs.
A comment tag that bwa-mem3 also writes on the record (for example `NM:i:5` next to
the aligner's `NM`) is left out; bwa appends it anyway
([#1004](https://github.com/fg-labs/bwa-mem3/pull/1004)). The rest of the comment is
copied as it is, a tag it repeats itself included.

Under `--bam` and `--meth`, each TAB-separated `TAG:TYPE:VALUE` token of type `A`, `i`, `f`, `Z`
or `H` becomes a tag instead (`--meth` leaves out `YS:Z` and `YC:Z`). Any other token, and an `i`
value outside -2^31..2^32-1, is left out without a warning.

#### `-V` — reference header in XR tag

Emits the reference FASTA header line for each alignment position as an `XR`
SAM tag.

Under `--meth`, `XR:Z` instead carries the Bismark read-conversion direction
(`CT`/`GA`) and this reference-annotation use of `XR` is suppressed — see
[Methylation Reference → Flags](../methylation/flags.md).

#### `--md STR` — which `MD` tag to write

`full` (the default), `short` or `none`. Each mapped record carries `NM` and,
unless `none`, `MD`; `XA`/`XB` entries never carry `MD`.

- `full` lists every reference base the read differs from, so on a record that
  carries `SEQ`, `CIGAR` + `SEQ` + `MD` rebuilds the reference and
  `samtools calmd` agrees with it. Under `--meth` that includes every
  bisulfite or enzymatic conversion, so a typical EM-seq read's `MD` names dozens of converted reference `C`s (or `G`s).
  The exception is an ambiguous reference base (`N` or another IUPAC code):
  the index stores it as a random `A`/`C`/`G`/`T` and `MD` names that stored
  base, so across such a column the rebuilt reference and `samtools calmd`
  run against the original FASTA can disagree. A secondary record (flag
  `0x100`) is written without `SEQ`, so it cannot be rebuilt this way, and
  `samtools calmd` skips it.
- `short` lists only the mismatches `NM` counts. Under `--meth` it leaves out
  the conversions the scoring matrix frees (under `--meth-context cpg`, only
  those at a CpG), and `MD`'s mismatch count equals `NM` minus the gap bases.
  An ungapped read with no mismatch `NM` counts (no real variant or
  sequencing error) and only conversions the scoring matrix frees is
  `MD:Z:<aligned length>`; a conversion it does not free (a non-CpG one under
  `--meth-context cpg`) and a deletion still appear. Each
  column it leaves out reads as a match, so `CIGAR` + `SEQ` + `MD` rebuilds the
  read's base there. For a left-out conversion that is the converted
  reference at that column. Where the read kept a methylated `C` (or `G`), the
  column is a match and the rebuilt base is the real reference. A read that has
  both is rebuilt as a mix that is neither the real nor the converted
  reference. `samtools calmd` compares against the real reference, so it
  reports any `MD` that leaves out a mismatch as different.
  Under `--meth-scoring collapsed` it also leaves out the mirror-direction
  `C`/`T` and `G`/`A` variants, exactly as `NM` does (see
  [how `NM`/`MD` are computed](../methylation/overview.md#how-nmmd-are-computed-under---meth)).
  Those also rebuild as the read's base, which is neither the real nor the
  converted reference (a reference `T` read as `C` rebuilds as `C`).
  Without `--meth`, `NM` counts every literal mismatch, so `short` is the same
  as `full`.
- `none` writes no `MD` tag and skips building it. `NM` is unchanged.

`--md` was added in [#754](https://github.com/fg-labs/bwa-mem3/pull/754); bwa
and bwa-mem2 always write the `full` form. `--compat` refuses `--md none`, since
the upstreams always write `MD` (override with `--compat-allow-divergent`).

#### `-Y` — soft-clip supplementary alignments

Uses soft clipping instead of hard clipping for supplementary alignments.
Some downstream tools require this.

#### `-M` — mark shorter split hits as secondary

Marks the shorter alignment in a split read as secondary (sets `0x100` flag)
rather than supplementary. Required for compatibility with tools that do not
handle supplementary alignments (e.g. Picard's duplicate-marking before
certain versions).

#### `-j` — treat ALT contigs as primary

Treats ALT contigs as part of the primary assembly by ignoring the
`<idxbase>.alt` file. Use when your workflow does not include ALT-aware
postprocessing.

#### `--alt-project MODE` — let ALT haplotypes decide placement

Off by default. Lifts alignments to ALT contigs onto the primary assembly through
the index's `.alt` sidecar, before pairing and MAPQ, so that an ALT match can
decide where a read is placed. `MODE` is `primary`, which drops the ALT hits it
cannot lift, or `keep-alt`, which leaves them on their ALT contigs. Not with `-j`,
and refused under `--compat` unless you add `--compat-allow-divergent`. See
[ALT projection](mem-alt-project.md) for the output, the lift rules and the
placement caveats.

#### `--alt-project-exclude-bed FILE` — restrict which `.alt` alignments lift

Off by default. With `--alt-project`, skips each `.alt` line whose
primary-assembly footprint overlaps an interval in the BED file `FILE`. See
[ALT projection](mem-alt-project.md#--alt-project-exclude-bed-file--restrict-which-alt-alignments-lift).

#### `--alt-project-min-gap INT` — experimental cross-locus ambiguity guard

Default 0 (disabled). With `--alt-project`, refuses a lift that does not score more
than `INT * -A` above every competing hit at a different locus. See
[ALT projection](mem-alt-project.md#--alt-project-min-gap-int--experimental-cross-locus-ambiguity-guard).

### Scoring

All scoring flags accept integer values. Changing `-A` (match score) scales
the penalty flags that default to multiples of `-A`; explicit overrides of
individual flags are unaffected.

| Flag | Default | Meaning |
|------|---------|---------|
| `-A INT` | 1 | Score for a sequence match. Scales `-T`, `-d`, `-B`, `-O`, `-E`, `-L`, `-U` unless overridden. Must be in 1..127: the alignment kernels store it in 8 bits, and a score of 0 or less leaves nothing to align. |
| `-B INT` | 4 | Mismatch penalty. The effective value (after `-A` scaling, so `-A 33` alone gives 132) must be in 0..128: the kernels store its negation in 8 bits, and a negative penalty would score a mismatch above zero. |
| `-O INT[,INT]` | 6,6 | Gap open penalty for deletions and insertions respectively. Must be non-negative: a negative open is rejected, because the SIMD alignment kernels do not compute it exactly (upstream accepts it). |
| `-E INT[,INT]` | 1,1 | Gap extension penalty per base. A gap of length k costs `-O + -E * k`. Must be positive, and each effective `-O + -E` sum at most 536870911 (2^29 - 1). |
| `-L INT[,INT]` | 5,5 | Clipping penalty for 5' and 3' ends. Each value must be in 0..536870911 (2^29 - 1): the extension kernels add it to the read's best possible score in an `int`. A negative value is refused: it clips no more than `-L 0` and only narrows the extension band at the read ends, so use `-L 0` for no clipping penalty. |
| `-U INT` | 17 | Penalty for an unpaired read pair (affects mate-rescue scoring). Must be non-negative. |
| `-T INT` | 30 | Minimum alignment score to output. Alignments below this threshold are not reported. Must be a complete integer in the `int` range (negative values are accepted). |

> **Note — --meth overrides scoring defaults**
>
> When `--meth` is active, bwa-mem3 applies `-L 10 -U 100 -T 40 -M -C` plus a
> mode-dependent mismatch penalty: `-B 4` for `--meth-scoring genomic` (the
> `--meth`/`--meth=emseq` default) and `neutral` (the `--meth=taps` / `--meth=5base`
> default), and `-B 2` for `--meth-scoring collapsed` (bwameth-compatible).
> `-L`, `-U`, `-T`, `-M` and `-C` mirror bwameth's `bwa mem -T 40 -B 2 -L 10 -CM`
> (with `-U 100` for paired-end); `collapsed` also takes its `-B 2`. The scoring values (`-B`, `-L`, `-U`, `-T`) can still be overridden
> by passing the flag explicitly, in any position relative to `--meth`; `-M` and
> `-C` cannot, since bwa has no option that unsets them.
>
> Those constants are quoted at bwameth's match score (`-A 1`) and scale with
> `-A` like every other score-derived default above: under `-A 2` the effective
> values are `-L 20 -U 200 -T 80` and `-B 4` (collapsed) / `-B 8` (genomic and
> neutral).

### Paired-end

#### `-I FLOAT[,FLOAT[,INT[,INT]]]` — insert size distribution

Specifies the mean, standard deviation (default: 10% of mean), maximum
(default: 4 sigma above mean), and minimum of the insert size distribution for
FR-orientation paired-end reads. By default bwa-mem3 infers these parameters
from each batch of reads separately, so the estimate can differ between batches
(see [`-K`](#-k-int--fixed-batch-size)). Provide them explicitly for speed, to
use one distribution for every batch, or when the reference is short and
inference may be inaccurate.

> **`-I` replaces inference; it does not seed it.** Only the FR distribution is
> set, and the estimation pass is skipped, so FF/RF/RR are left without one for
> the whole run — inference would have built a distribution for every
> orientation clearing its thresholds. Pairs in an orientation without one are
> never flagged proper (`0x2`), get no mate rescue, and are skipped when scoring
> the best pair. Nothing is *filtered* by orientation, but the run is not
> otherwise unchanged either: the FR values you supply replace the inferred
> ones, which shifts proper-pair flags, rescue windows and MAPQ on their own.
> The non-FR gap matters most where such an orientation is genuinely populated
> (Hi-C, mate-pair). bwa and bwa-mem2 handle `-I` the same way; `--compat` does
> not affect it.

To fix the distribution for the whole run without these limits, estimate it once
with [`pestat`](pestat.md) and pass it with `--insert-size-file` (below).

#### `--insert-size-file FILE` — insert-size distribution from pestat

Uses the insert-size distribution that [`bwa-mem3 pestat`](pestat.md) wrote to
`FILE`, all four orientations (FF, FR, RF, RR), for every batch, in place of the
per-batch estimate. By default `mem` estimates the distribution from each `-K`
batch alone, so on an input ordered by position (or any input whose insert sizes
change along the file) proper-pair flags, pairing, mate rescue and MAPQ can
depend on `-K`, `-t` and input order. With the file the distribution does not:
every batch is paired against the same one, with the same proper-pair bounds and
mate-rescue windows. Where two placements or pairings score the same, the one
emitted still follows the read's position in the input under the default
[`--tie-break index`](#--tie-break-str--what-seeds-equal-score-tie-breaks); add
`--tie-break name` so that each read's records do not depend on input order.
The records still come out in input order, so reordering the reads reorders
them, and the `@PG` command line names the files given. With
[`--fastq-list`](#--fastq-list-file--many-fastqs-each-with-its-own-read-group)
every row is paired against the file's distribution, as in a run on that row
alone with the same file. Off by
default; without the option the output is unchanged (alignment records and
stderr compared with a build from before the option, on generated 2x100
libraries, standard and `--meth`, on macOS arm64, NEON: an Apple M1 Max).

The file goes through the same path as `-I`: an orientation the file marks
failed gets no proper pairs and no mate rescue, as under `-I`, and a file in
which only FR is estimated, with a positive standard deviation, gives the same
alignment records (the `@PG` command line aside) as `-I` with the four values
`pestat` prints and the same other options. That holds by construction, since both set the same four FR numbers
and mark the other orientations failed, so on every SIMD tier; the regression
test checks it on a generated 12,000-pair 2x100 library at default settings and
under `--compat=bwa-mem2`, and on 3,000 bisulfite pairs under `--meth` (CI:
Linux x86-64, AVX2, on a GitHub-hosted Ubuntu 24.04 runner; also macOS arm64,
NEON, on an Apple M1 Max). Unlike `-I`, FF, RF and RR keep their own distributions
when the file has them estimated. The file is read and checked before the
index loads; a malformed file, a format line other than
`# bwa-mem3 pestat format 1`, a missing `mode` line, a missing or repeated
orientation, a `low` or `high` that is not an integer, an `avg` or `std` that is
not a finite number, a `failed` other than `0` or `1`, or, in an estimated
orientation (`failed` 0), bounds that do not satisfy `1 <= low <= high` or a
negative standard deviation is an error, as is giving `-I` too. A failed
orientation needs the same integers and finite numbers but not those two range
checks (`pestat` writes `0` for each value of an orientation with too few pairs
to estimate, and the values it computed for one it marks failed because it has
under 5% of the most common orientation's pairs). Given more than once, the
last file is used, as the last `-I` is, with a warning naming both. With
single-end input the file is read and checked but has nothing to pair, and
`mem` warns that it is not used. A standard
deviation of 0, which `pestat` writes for a library of one fragment length, is
accepted (`-I` refuses it). Under `--meth`, give a file from `pestat --meth`:
the file's `mode` line records how its sample was aligned, and `mem` refuses a
file estimated without `--meth` for a `--meth` run and the reverse. Under
`--meth` the line names the chemistry and the scoring mode `pestat` aligned
with, and `mem` warns, and uses the file, when its own chemistry or
`--meth-scoring` mode is not the file's. No other option is recorded:
[`pestat`](pestat.md#output) aligns with `mem`'s defaults.

Under [`--compat`](#--compattarget--byte-identical-output-for-another-aligner) a
file is allowed only when `-I` can express it: only FR is estimated, its
standard deviation is above 0, and `-I` accepts its mean and standard deviation.
Not every file `pestat` writes is one (it estimates every orientation with
enough pairs, and writes a standard deviation of 0 for one fragment length).
Such a file is `-I` with the same four values,
an input both upstreams take, so the output is the target's output with that
`-I`, with the same exceptions as any `--compat` run (the correctness fixes that
apply under `--compat` too, such as how a [`-p`](#-p--smart-pairing) batch
ends on input that mixes pairs and unpaired reads). An FR row `-I` would refuse
(a mean and standard deviation whose mean ± 4 standard deviations leaves the
integer range) has no `-I` equivalent and is refused. A file with FF, RF or RR
estimated sets a distribution the upstreams' `-I` cannot (it sets FR alone), and
a file with FR standard deviation 0 is one no `-I` can give (bwa-mem3's `-I`
refuses it, and the upstreams divide by it, so their pair scores are not
numbers, where `mem` counts every in-bounds insert at the mean). `--compat`
refuses either with the other bwa-mem3-only levers, and
`--compat-allow-divergent` downgrades that to a warning. To keep `--compat`'s
output with FF, RF or RR estimated, pass the `-I` value `pestat` prints instead,
or mark the FF, RF and RR rows failed. Both need FR estimated with a positive
standard deviation: `pestat` prints no `-I` value when FR was not estimated (an
RF-only library, say) or has standard deviation 0, and marking the other rows
failed in a file without FR leaves every orientation failed, a file `mem`
refuses. Such a library has no `--compat` equivalent.

#### `-m INT` — mate rescue rounds

Maximum number of mate-rescue attempts per read. Reduce to speed up alignment
on data where the default (50) wastes time on unrescuable pairs. See
[Settings profiles](../best-practices/settings-profiles.md) for the benchmarked
`-m 10` recommendation. `INT` must be in `0..2147483647`.

#### `--rescue-kmer[=K]` / `--rescue-band INT` — banded mate rescue (opt-in, not byte-identical)

Mate rescue Smith-Watermans a read against a reference window sized by the insert
distribution — on the order of a kilobase for a ~150 bp read — and that unbanded
window is the single largest kernel in the aligner on paired WGS. `--rescue-kmer`
finds the read's dominant K-mer exact-match diagonal within the window and bands the
rescue SW to that diagonal ± `--rescue-band` (default 50 bp), falling back to the full
window when no anchor is found — or when the banded window would come out shorter than
the read, which cannot host a full-length rescue alignment. The `kswv` kernel is
unchanged — it is simply handed a shorter reference window — so the speedup comes from
doing far less DP. A narrowed window whose rows plus the read length still pass 32768 (which
takes a `--rescue-band` of about 16 kb or more) runs the scalar `ksw_align2` over the full
window instead, so it is not banded: the scalar route, which also takes the long windows the
kernels cannot hold or have no staging room for, never narrows, so always routing a narrowed
long window the same way keeps its result from depending on what else is staged. A window of
any length whose read's score could pass 32767 (the read length times the match score above
32767, never at the default `-A 1`) also runs the scalar `ksw_align2` over the full window, since
the 16-bit kernels would wrap its score, so it is not banded either.

The anchor index keeps one query position per K-mer, so each window K-mer casts a single
diagonal vote. Chaining every occurrence instead would never miss a vote on the true
diagonal, but costs a walk whose length grows as `read_length / alphabet^K` — which is what
makes small K slow. Measured on a 644k-pair simulated bisulfite set (chr20, 150 bp, `K=6`,
`-t 16`) on a 16-vCPU Graviton4 host (arm64, NEON tier), single-position indexing narrows
98.29 % of scans against chaining's 98.84 %, at equal-or-better accuracy (recall at MAPQ ≥ 60
1204271 vs 1204266 of 1288884 primaries; one confident mismap either way) and ~1 % less wall
time — 13.46 s against 13.58 s.

`K` ranges over `1…16` — a K-mer code has to fit the `uint32` the anchor index packs it
into, so larger values are rejected rather than silently treated as `K=16`. Bare
`--rescue-kmer` selects `K=6`. Smaller K makes the anchor scan degenerate and slow (the
diagonal vote's hash chains grow as `read_length / alphabet^K`); larger K lowers the
fraction of rescues that find an anchor. K=6 is the measured wall-time peak (~−22% on the
rescue-heavy WGS tail). `--rescue-band` takes `1…1000000` bp; the default 50 bp band means
the narrowed window is the read length plus 100 bp, against the ~kilobase full window. It sizes
only the `--rescue-kmer` band, so an explicit `--rescue-band` without `--rescue-kmer` (`--fast`
included, outside `--meth-context cpg`) does nothing and says so in a warning.
Under `--meth` the anchor scan collapses to three letters on each pair's bisulfite strand
(C→T for OT, G→A for OB) so exact K-mers survive the conversion; the SW still scores the
real bases with the methylation matrix.

The value must be attached with `=`: `--rescue-kmer` takes an *optional* argument, so
`--rescue-kmer 6` selects the bare default and leaves `6` as a positional argument. Write
`--rescue-kmer=6`.

**Off by default and NOT byte-identical.** A narrowed window computes a different
suboptimal alignment score, so a rescued read's `csub` — and therefore its MAPQ — can
change; ~0.2% of records move. Truth-based ROC (holodeck simulated hg38 WGS, and
bisulfite chr20) shows accuracy neutral-to-positive and confident (MAPQ ≥ 60) mismaps
unchanged across `K = 1…16`.

**Not part of [`--fast`](#--fast--speed-preset-opt-in-not-byte-identical)**, except under
`--meth-context cpg` (see `--fast` below). The wall-time
figures above were measured against unpruned rescue. Any non-zero K turns off
[exact rescue pruning](../developer-guide/rescue-pruning.md) for the run, which the default and
`--fast` both use wherever the tier and scoring admit it. Where pruning runs, `--rescue-kmer` is
slower, not faster (see `--fast` below). An explicit `--rescue-kmer[=K]` still works on any run,
`--fast` included.

#### `--rescue-skip` — drop hopeless mate rescues (opt-in, not byte-identical)

`--rescue-kmer` alone always runs the rescue SW: a window with no usable anchor simply
falls back to the full width. `--rescue-skip` instead declines the rescue outright when
the best diagonal clears neither an absolute vote floor nor a fraction of the distinct
K-mers the anchor index actually holds for the query. That index stops inserting at 768
distinct codes, so the denominator is the read's full distinct-K-mer count only up to that
point — which at short-read lengths it always is, since a 150 bp read yields only ~145
6-mers in total. Removing SWs is a larger saving than shortening them.

`--rescue-skip` takes an *optional* `true|false` argument: bare `--rescue-skip` (or
`--rescue-skip=true`) enables it, and `--rescue-skip=false` is the explicit opt-out. As with
`--rescue-kmer`, the value must be attached with `=` — `--rescue-skip false` leaves `false` as a
positional argument (reported with a diagnostic pointing at the `=` form, not silently enabling the
skip). Only `true|false` are accepted.

When enabled, requires `--rescue-kmer` — the decision reuses the same anchor scan, so
`--rescue-skip` (or `--rescue-skip=true`) with `--rescue-kmer=0` is rejected rather than silently
ignored. `--rescue-skip=false` needs no anchor scan, so it carries no such requirement.

**This changes which reads map, not just their MAPQ, and it costs recall.** A read the
full-window SW would have rescued can now stay unmapped. Measured against `--rescue-kmer`
alone on real bisulfite data, on the same 16-vCPU Graviton4 host (arm64, NEON tier): 16 lost
alignments at MAPQ ≥ 30 per 200k primaries on 125 bp WGBS, and 420 per 2M on 75 bp em-seq.
Which reads are lost is tier-dependent in principle, since the rescue SW is one of the
per-ISA kernels — these are the NEON numbers.

The cost scales with read length, because the vote floor does not. A 150 bp read offers
~145 6-mers and a 75 bp read ~70, so the same 10-vote floor is twice as harsh a test on
short reads — skipping 14 % of scans at 150 bp, 42 % at 125 bp and 79 % at 75 bp. Treat it
as a speed/recall trade to evaluate on your own read length, not a free win.

**Not part of [`--fast`](#--fast--speed-preset-opt-in-not-byte-identical)**, which is a
characterized speed preset rather than a recall trade. `--fast` does not set `--rescue-kmer`
either (outside `--meth-context cpg`, where it keeps `--rescue-kmer=6`), so `--fast --rescue-skip`
is rejected like a plain `--rescue-skip`. Combining them
explicitly (`--fast --rescue-kmer --rescue-skip`) is supported, and the `--fast` audit line
then names both.

#### `--max-rescue-window INT` — skip mate rescue over long windows (opt-in, not byte-identical)

Mate rescue searches, for each anchor and each pair orientation not already satisfied, a
reference window as long as that orientation's proper-pair insert-size range plus the mate's
length. When the range is wide, the window is too: on paired reads in a repeat such as a
centromeric satellite, inference can give an orientation a range of tens of kilobases
([#810](https://github.com/fg-labs/bwa-mem3/issues/810): an RF bound of 34 kb), and every rescue
in that orientation then aligns the mate against a window that long, at a large cost in time and
memory for reads that are often artifacts. `--max-rescue-window INT` skips each such rescue whose
window is longer than `INT` bases, before its reference is fetched or any Smith-Waterman runs.

- The window length is the insert-size range plus the mate's length, `high - low + mate length`,
  measured **before** the window is clipped to the contig ends, so it depends only on the
  orientation and the mate's length: within a batch the cap skips the same orientations for
  anchors with equally long mates, wherever they lie. Different mate lengths can produce
  different cap decisions. The bounds are inferred per batch (unless `-I` sets them), so an
  orientation can be skipped in one batch and kept in another, and which one can move with `-K`.
  A window exactly `INT` long is kept.
- It is measured **before** `--rescue-kmer` narrows a window: narrowing needs the window fetched
  and scanned, the work this option exists to avoid, so a window longer than `INT` is skipped
  even where `--rescue-kmer` would have banded it shorter.
- A skipped rescue is handled as one whose Smith-Waterman found nothing: it adds no region to the
  mate's list, and the rest of mate rescue (the list's dedup, the other orientations and anchors)
  runs as it would after such a failure. Insert-size inference and the proper-pair bounds are
  unchanged. A mate that only such a rescue would have placed stays unmapped (or keeps its other
  placements), and whatever used the missing region can change with it: the pair's pairing,
  proper-pair flag, mate fields and MAPQ, and which later rescues for that mate are skipped as
  already covered.
- `0`, the default, sets no cap, and output excluding `@PG` is byte-identical to a run without the option. Values
  run `0…2147483647`; anything else is an error.

**Off by default; a nonzero cap can change output.** A mate that only a skipped rescue would
have placed stays unmapped, so the output may differ from the uncapped run, bwa and bwa-mem2.
A nonzero cap that keeps every window leaves output excluding `@PG` unchanged. `--compat`
refuses any nonzero cap (unless `--compat-allow-divergent`), even when no window exceeds it.
It has no effect on single-end input or with `-S`. With `BWA3_RESCUE_PRUNE_STATS=1` the
`[RESCUE_PRUNE]` line counts over-cap candidates as `window_drops`: one per anchor and
orientation passing the post-pass same-contig and minimum-length guard. A window the
contig-end clip leaves too short to align, or one off the anchor's contig, is not counted.
The cap is checked before `--rescue-skip` can decline a candidate before SW, so this count
is not necessarily the number of avoided Smith-Waterman calls.

#### `-S` — skip mate rescue

Disables mate rescue entirely. Faster but may reduce sensitivity for
discordant pairs.

#### `-P` — skip pairing

Skips the pairing step; mate rescue still runs unless `-S` is also given.
Mate rescue is performed *before* the pairing step, so `-P` on its own leaves
the full rescue Smith-Waterman in place. On Hi-C, where the goal is to skip
rescue too, use `--hic` (or spell out `-5SP`).

#### `--hic` — Hi-C preset

Equivalent to `-5SP`, and nothing more: leftmost-coordinate primary, skip
mate rescue, skip pairing. `-5SP` keeps working unchanged; this is an alias
for the invocation Arima, Juicer and Omni-C pipelines already pass, given a
name so it is greppable in a pipeline and self-documenting in `--help`.

Note that minibwa spells its equivalent `--hic` as `-5P`, because it gates
mate rescue inside the pairing step rather than before it: its
[`map-main.c`](https://github.com/lh3/minibwa/blob/master/map-main.c) maps
`--hic` to `-5P` (setting `PRIMARY5 | NO_PAIRING`, no separate no-rescue bit),
and mate rescue runs only inside the pairing routine
([`pe.c`](https://github.com/lh3/minibwa/blob/master/pe.c), reached from the
`!NO_PAIRING` block in
[`map-algo.c`](https://github.com/lh3/minibwa/blob/master/map-algo.c)), so `-P`
skips it wholesale and no `-S` is needed. The letters
differ between the two tools; `--hic` means the same thing in both, which is
the point of having it.

Not to be confused with
[`--rescue-skip`](#--rescue-skip--drop-hopeless-mate-rescues-opt-in-not-byte-identical),
which is not a Hi-C
preset: it leaves the rescue stage, pairing and insert-size estimation all
enabled and only drops the individual rescue attempts whose k-mer anchor fails
a vote floor. Hi-C wants those paths off wholesale, which is what `-5SP` does.

See [Hi-C and other wide-insert data](../user-guide/memory-and-data-types.md#hi-c-and-other-wide-insert-data)
for why this matters for memory as well as speed.

### Filtering

#### `-c INT` — skip repetitive seeds

Seeds with more than `INT` occurrences in the reference are skipped. Lowering
this (e.g. to 50) speeds up alignment of highly repetitive reads but may
reduce sensitivity. Raising it increases sensitivity in repeat-heavy regions
at a cost in runtime.

#### `-D FLOAT` — chain length fraction

Drops chains shorter than `FLOAT` times the longest overlapping chain. The
default (0.50) discards chains that are less than half the length of the best
chain. `FLOAT` must be in `0..FLT_MAX` (about `3.4e38`).

#### `-W INT` — minimum seeded bases

Discards chains with fewer than `INT` seeded bases. Raising this filters out
very short, low-confidence chains. `INT` must be in `0..2147483647`.

#### `--min-ext-len INT` — skip Smith-Waterman extension of short seeds

Off by default (`0`) → output byte-identical to baseline. When `INT > 0`, a short
seed (< `INT` bp) is dropped before banded Smith-Waterman **only if its chain
still has a longer anchor seed** — its extension is then redundant (the anchor
already covers it), so skipping it is near output-neutral (~10 % less alignment
CPU at `30`). A chain whose seeds are *all* short is left untouched, so the filter
never empties a chain or drops a read: it is recall-safe by construction. `30` is
the recommended value. For the benchmarks, behavior details, and validation
status, see
[Settings profiles → `--min-ext-len 30`](../best-practices/settings-profiles.md#short-seed-extension---min-ext-len-30).
`INT` must be in `0..2147483647`.

#### `--max-extend-chains INT` — cap chains extended per read

Off by default (`0`) → output byte-identical to baseline. When `INT > 0`, only the
top-`INT` chains by weight (after chain filtering) reach banded Smith-Waterman
extension; the remaining lower-weight chains are dropped before extension. This is
the only lever that reduces the *number of chains extended* per read, so it is
orthogonal to the seed- and SW-per-chain levers and adds a real marginal speedup on
top of them (~15 % marginal alignment CPU on top of `--fast`, ~23 % standalone, at
`5`). It is **not** byte-identical: dropping candidate chains removes low-weight
secondaries, so `XS`, secondary alignments, and `MAPQ` can shift on multi-mapping
reads. High-confidence (uniquely-placed) reads are unaffected. The cap is a safety
no-op for pathological reads with more than 4096 chains (`MAX_EXTEND_CHAINS_CAP`):
those reads extend all of their chains as usual, so `--max-extend-chains` has no
effect on them. `--fast` sets `20`. For the accuracy/speed curve and validation status,
see
[Settings profiles → `--max-extend-chains`](../best-practices/settings-profiles.md#chain-extension-cap---max-extend-chains).
`INT` must be in `0..2147483647`.

#### `--adaptive-band` — adaptive banded Smith-Waterman for medium-length reads

> **Kilobase-scale long reads are not currently supported at default settings.**
> `bwa-mem3 mem` is not practical on PacBio HiFi (~15–20 kb) or ONT reads.
> This lever helps the **medium-length** end of its range (e.g. SBX at ~240 bp,
> where it is validated); it does **not** make HiFi/ONT usable. For a true
> long-read workload use minimap2. Tracking issue: bounding long-read extension
> memory (fg-labs/bwa-mem3#238).

Off by default → output byte-identical to baseline. When set, banded extension
starts at a tight band and expands each pair only to the band its chain's seed
geometry actually needs (the inter-seed indel), rather than the fixed `-w` band
(100) for every extension.

**When to use it: medium-length reads.** The band only constrains the DP matrix
when the extension's reference window exceeds it (`ref_window > 2·w+1`), which
happens once reads are roughly ≥ 200 bp. So this is a lever for the
**medium-length** range — SBX (HG002, ~240 bp), where it cuts alignment CPU by
**~25 %**. It nominally applies to PacBio HiFi and ONT too, but kilobase-scale
reads are not practical at default settings (see the caveat above), so in practice its
usable range today is medium reads, not true long reads. On short-read data (WGS ~150 bp, WES ~76 bp) the extension matrix is
already smaller than the band, so there is nothing to trim: those reads run on the
8-bit kernel, which this option deliberately leaves untouched, making it a **no-op
on short reads** (enabling it on a WGS/WES run neither helps nor hurts).

**Accuracy:** placement is unchanged (holodeck `sim-wgs-place`: MAPQ-60+ mismaps
identical to default) and indel representation is preserved — indels up to the
chaining limit still emit a single `D`/`I` CIGAR, matching the `-w 100` default,
so small/mid-size indel callability is unaffected.

**Not byte-identical when on.** Like `--fast`, enabling it shifts a small number of
borderline secondary alignments (starting tight and expanding can change which of
several near-tied placements wins). It is therefore an opt-in flag, not a default.

#### `--no-adaptive-band` — force exact extension (opt out of `--adaptive-band`)

Disables adaptive banded Smith-Waterman, restoring the exact full-width `-w`
extension. This makes the **extension step** byte-identical to a run without
`--adaptive-band` (the adaptive-banded extension introduced in
[fg-labs/bwa-mem3#194](https://github.com/fg-labs/bwa-mem3/pull/194); it is the same full-width
code path, by construction) — it does **not** make a whole `--fast` run
byte-identical, since `--fast`'s other levers
([`--max-extend-chains`](https://github.com/fg-labs/bwa-mem3/pull/193),
[`--smem-dedup`](https://github.com/fg-labs/bwa-mem3/pull/187), …) can
still change output. It is the explicit opt-out for `--adaptive-band` and matters mainly under
`--fast`, which turns `--adaptive-band` on for you: passing `--no-adaptive-band`
alongside `--fast` keeps that one lever off (exact extension) while retaining the rest
of the preset.

The opt-out is order-independent and always wins: `--no-adaptive-band` beats an explicit
`--adaptive-band` given in either order, and beats the `--adaptive-band` that `--fast`
enables. On the default preset (where `--adaptive-band` is already off) it also disables the
on-by-default **certified** adaptive band, forcing the exact full-width code path there too:
output stays byte-identical, but the run forgoes the certified band's speedup — that is precisely
what `--no-band-cert` toggles on its own.
The resolved state is recorded on the `--fast` audit line — `[M::main_mem] --fast: …
--no-adaptive-band …` — so the run record shows exact extension was in force (the off
state would otherwise be invisible).

#### `--keep-contained-ext` — opt out of the contained-seed extension skip

By default, `bwa-mem3 mem` skips the banded Smith-Waterman extension of a seed that the
post-extension containment purge (Pass 3) is going to discard anyway. Pass 3 purges a seed when
an earlier kept alignment contains it and no comparably long, earlier, unpurged seed of its chain
overlaps it on another diagonal. That decision reads the seed, the alignments Pass 3 has already
kept and the fates of the chain's earlier seeds, never the seed's own extension, so the
extension driver **stages** the work and lets Pass 3 say which seeds it needs:

- The first pass **holds back** each seed that lies on the diagonal of an earlier seed of the
  same chain (the pieces of one alignment split by mismatches, and the shorter re-seeded copies
  inside a long seed): the earlier seed's extension nearly always covers it. On a read longer
  than 151 bp it holds back every seed but its chain's first, whatever the diagonal: a long
  read's chain also carries seeds on nearby diagonals (pieces split by an indel), which the first
  seed's extension usually covers too. Every other seed is extended in the main batch, as without
  staging.
- Pass 3 then runs unchanged over every seed. A held-back seed it purges before the read pauses
  (below) is never extended.
  When it is about to **keep** a held-back seed, or to enter its fallback scan (taken once a
  kept alignment has no bounds) with held-back seeds still ahead, it pauses the read there.
- The paused reads' remaining held-back seeds, from the slot Pass 3 paused at on, whatever
  Pass 3 will decide for them, are extended in a **second batch**, and Pass 3 resumes
  each read where it paused; it may still purge some of those seeds. On aarch64 a read longer
  than 151 bp takes up to three second batches (`BWA3_EXT_WAVES`): each but the last extends
  only the seed the read paused on (a read paused for the fallback scan has all its held-back
  seeds ahead extended at once), so the resumed Pass 3 often purges the next held-back seed
  inside the alignment just made; the last extends the rest. One length,
  `BWA3_EXT_WIDE_MINLEN`, sets both this and the wider hold-back above.

The skip is **byte-identical** to the reference extension path on all read lengths, single-
and paired-end, `--meth` included, by construction: the choice of seeds to hold back only moves
work. A seed is skipped only when Pass 3's own test, on the alignments it has kept, purges it,
and every alignment Pass 3 reads has been extended. No seed leaves the chain, so seed coverage
and MAPQ are untouched. The argument reads nothing of the scoring, read length, `-w`, `-L`, `-d`,
presets or thread count, so no scoring envelope applies (it is the comment above
`ext_staged_mode` in `src/bwamem.cpp`). `test/regression/staged_ext_byte_identity.sh` requires
the default to match `--keep-contained-ext` on phiX-derived fixtures in CI (Linux x86_64, AVX2
tier, clang-19), and `BWA3_CHAIN_STATS=1` reports how the run resolved its held-back seeds
(`staged_deferred`, `staged_purged`, `staged_late`, `staged_batches`, `staged_full_reads`,
`staged_hash_chains`; see
[Performance](../whats-different/performance.md#chaining-and-extension-setup)).

That argument is the design; the measured identity is narrower. On an Apple M2 Max (arm64, NEON
tier, Apple clang 21.0.0), records matched the previous default's (the two-wave deferral, measured
against the reference path below) on 200k real 150 bp chr21 pairs and wgsim 100 bp and
250 bp chr21 pairs (each also run single-end), 300 1.5–8 kb chr21 reads, E. coli and phiX pairs,
and `--meth` chr21 and phiX pairs, in both index layouts (default and `--compact-occ`), for the
default, `-t 1`, `--keep-contained-ext`, `BWA3_EXT_STAGED=0`, `BWA3_EXT_WAVES` (`0`, `1`, `6`
and a malformed value), `BWA3_P3_FORCE_FALLBACK=1`, `--compat=bwa-mem2` (every set but the
`--meth` ones) and `-a` (the chr21 pairs and long reads). The hg38 timing runs below compared
records too.

It changes only which seeds are extended, never the output, which is why it is on by default.
Against the two-wave deferral it replaced (same-host A/B, clang 19.1.7, default `mem`, CPU =
user+sys, paired per-run medians of 12 runs on AMD Zen 4 and 6 elsewhere), on 5M 150 bp WGS
pairs (hg38, HG00096) at `-t 16`, paired-end / single-end: AMD Zen 4 (x86-64) −0.52% / −0.71%
at the AVX-512BW tier and −0.92% / −0.71% with the AVX2 tier forced; AMD Zen 3 (x86-64, AVX2)
−0.78% / −1.55%; Intel Sapphire Rapids (x86-64, AVX-512BW) −0.29% / −0.65%; AWS Graviton4
(arm64, NEON) −1.61% / −2.85%. On 2M simulated chr21 pairs at `-t 8` it saves 9–15% CPU on the
same hosts, and with `--meth` (5M EM-seq pairs, Zen 4 and Graviton4) it is neutral within noise.
Alignment records were identical in every run. It was not timed against the reference path
(`--keep-contained-ext`) directly.

**The two-wave deferral** (`BWA3_EXT_STAGED=0`) is the mechanism the staged extension
replaced, kept as a reference leg for the regression tests. It defers only a seed **strictly
contained** (same diagonal, query subinterval) in a longer seed of the same chain past the main
extension batch, runs the same containment test the purge applies against the container's
post-extension coordinates, and extends a seed that test does not confirm in a second batch.
It is byte-identical too, but by a proof with one envelope. It purges a deferred seed only
when the purge's containment test confirms it against its longest same-diagonal container's
extended alignment. The reference path decides that seed against the alignments the purge has
*kept*, and the two can only differ when the container itself was purged by some earlier kept
alignment `X`; the proof then needs `X` to contain the shorter seed too, which follows for the
coordinate and seed-length tests directly, and for the diagonal test exactly when the
maximal-gap bound (`cal_max_gap`) is non-decreasing in the distance from the alignment's edge,
which holds for every non-negative match score (`-A`). A negative `-A` is the one scoring
outside it, and `mem` now refuses any `-A` below 1, so the command line cannot reach it; the
extension driver (`mem_skip_contained_ext_sound`) still runs the reference path there under
`BWA3_EXT_STAGED=0`, as a guard of its own. The two-wave deferral was measured against the
reference path on AWS Graviton4 (`c8g.8xlarge`, arm64, NEON SIMD tier), clang-19: −2.9%
user-CPU on a 5M-pair WGS slice, −1.4% on a 5M-pair WES slice, −1.6% on a 5M-pair `--meth`
slice, all verified bit-for-bit identical to the reference path (records + header + count).

The skip is also in force under
[`--compat`](#--compattarget--byte-identical-output-for-another-aligner) (both targets), where
it was previously switched off out of caution. Under `--compat` the two-wave deferral was
measured byte-identical to `--keep-contained-ext` on an Apple M3 Ultra (arm64, NEON, Apple
clang 21.0.0), hg38, `-t 16`: 1 M HG002 WGS pairs under both targets at `-t 1` and `-t 16`,
1.86 M ~250 bp SBX reads, and 100 HiFi (`-x pacbio`) and 100 ONT (`-x ont2d`) reads. On 5 M
HG00096 pairs `--compat=bwa-mem2` ran 32.10-32.20 s against 33.17-33.35 s (3 interleaved runs
each; -3.4% wall and user CPU). The staged extension is checked under `--compat=bwa-mem2` and
`--compat=bwa-mem` by the regression scripts.

`--keep-contained-ext` opts out and runs the reference extension path (no deferral, every
seed extended in the main batch). Output is unchanged; it only adds extension work. Use it as an
escape hatch, or as a bit-exact A/B handle when comparing against an older binary that
predates the default. It works the same way under `--compat`.

`--skip-contained-ext` (the former opt-in spelling) is **deprecated**: it still parses, is a
no-op (it re-asserts the default), and prints `[W::main_mem] --skip-contained-ext is
deprecated: contained-seed skipping is now the default; pass --keep-contained-ext to opt
out`. `--keep-contained-ext` wins over it in either order.

#### `--extend-mate-concordant` — retain mate-concordant chains under a chain cap

Takes an optional window: `--extend-mate-concordant` (bare) = **auto**, sizing the
window to the estimated proper-pair insert bound (`pes[FR].high`, inferred from the
data during the run); `--extend-mate-concordant=INT` pins a fixed window in bp;
`--extend-mate-concordant=0` disables it; a fixed window must be in
`0..2147483647`. Off by default → no effect. When on (and
`--max-extend-chains` is capping a paired-end read), a chain that would be dropped by
the cap is instead **retained if it is concordant with one of the mate's chains** —
same contig, FR ("innie") orientation, within the window. It only does anything when
a chain cap is in effect, so it is a strict no-op without `--max-extend-chains`.

The window matters: too wide and it retains — and then extends — far/spurious
concordant chains, adding alignment CPU on chain-rich reads; sizing it to the
aligner's own proper-pair insert bound (the auto default) admits only genuine pair
anchors. With [`-I`](#-i-floatfloatintint--insert-size-distribution) the bound is
known up front and auto uses it from the first chunk on, whether or not that chunk is
read in slices. Without `-I`, auto uses a built-in default (1000 bp) until the first
successful FR insert-size estimate: a chunk with too few unique FR pairs publishes no
bound, so the default can outlast the first chunk, and a later failed estimate keeps
the previous bound. Under [`-p`](#-p--smart-pairing) the estimate is not carried from
one batch to the next, so without `-I` auto uses the 1000 bp default for every batch,
and `--fast -p` output can differ from the same pairs given as two files from the
second batch on.

**When to use it: `--meth`.** Bisulfite's collapsed 3-letter alphabet flattens chain
weights, so under `--max-extend-chains` the cap often drops a read's true low-weight
chain and starves PE pairing of the anchor that lets the true concordant pair win —
flipping both mates to a wrong concordant locus. This option recovers that anchor.
`--fast` enables it (auto) automatically, on non-meth data as well, where the cap
otherwise drops the true low-weight chain on some reads too
([#202](https://github.com/fg-labs/bwa-mem3/issues/202)).
The recovery is **partial** (it narrows, but does not fully close, the placement gap
to default), and with the auto window the alignment-CPU cost is **~1%** — sizing the
window to the insert bound is what keeps it there (a wide fixed window instead retains
and extends far/spurious concordant chains, costing 15–20% on chain-rich reads). See
the benchmarked per-dataset figures in
[fg-labs/bwa-mem3#195](https://github.com/fg-labs/bwa-mem3/pull/195).

**Not byte-identical when it retains a chain.** Like `--max-extend-chains`, keeping an
extra candidate can move `XS`, secondaries, and `MAPQ` on multi-mapping reads;
high-confidence placement is unaffected. For the placement/mismap validation, see
[Settings profiles → `--extend-mate-concordant`](../best-practices/settings-profiles.md#mate-concordant-chain-retention---extend-mate-concordant).

#### `-h INT[,INT]` — secondary alignment reporting

For each reported alignment, counts the other hits that score at least `FLOAT` (see `-z`)
times as much as it does. All of them are output in its `XA` auxiliary tag, or none if there
are more than the limit. The first integer is the limit when no counted hit is on an ALT
contig, and the second is the limit when at least one is. Defaults: 5, 200. A single value
sets both. Nothing is output above the second value, even when it is the smaller.
Each value must be in `0..2147483647`.

#### `-z FLOAT` — secondary score fraction

Fraction of the maximum alignment score used as the threshold for secondary
hit reporting with `-h`. Default: 0.80. `FLOAT` must be in `0..FLT_MAX`
(about `3.4e38`). A value other than 0.80 is refused under
`--compat=bwa-mem2`, since bwa-mem2 has no `-z` (see [`--compat`](mem-compat.md)).

#### `-u` — emit XB instead of XA

Outputs `XB` in place of `XA`. `XB` is an extension of `XA` that also carries
the alignment score and mapping quality for each secondary hit. Refused under
`--compat=bwa-mem2`, since bwa-mem2 has no `-u` (see [`--compat`](mem-compat.md)).

### Speed preset

#### `--fast` — speed preset (opt-in, not byte-identical)

`--fast` is a one-flag shorthand that sets these characterized speed levers:

```text
-m 10 -y 0 --min-ext-len 30 --smem-dedup --max-extend-chains 20 --adaptive-band --extend-mate-concordant --extend-tie-frac 0.95 --extend-tie-floor 1 --extend-csub
```

The list is not an exact equivalent of `--fast`. Under `--meth`, `--fast` uses
`--max-extend-chains 10` and adds `-s 2`; under `--meth-context cpg` it also sets
`--rescue-kmer=6`; and it switches the alignment-region dedup sort, which has no flag of its
own. Both are described below.

The contained-seed extension skip is not part of the preset: it is the byte-identical
default on every run (see
[`--keep-contained-ext`](#--keep-contained-ext--opt-out-of-the-contained-seed-extension-skip)),
so `--fast` neither enables nor reports it, and `--fast --keep-contained-ext` keeps the
opt-out.

`--adaptive-band` (see above) is included because it is a strict no-op on short reads
(the reads `--fast` primarily targets) and a ~25% alignment-CPU speedup on medium-length
runs (e.g. SBX ~240 bp), so bundling it only helps. Note kilobase-scale HiFi/ONT reads are
not practical at default settings regardless of this flag (see
[`--adaptive-band`](#--adaptive-band--adaptive-banded-smith-waterman-for-medium-length-reads)).
Pass [`--no-adaptive-band`](#--no-adaptive-band--force-exact-extension-opt-out-of---adaptive-band)
to opt back out — restoring the exact full-width extension step (byte-identical to a
run without `--adaptive-band`, the adaptive banding introduced in
[fg-labs/bwa-mem3#194](https://github.com/fg-labs/bwa-mem3/pull/194)) while retaining the rest of
`--fast`, whose other levers can still change output.

`--extend-mate-concordant` repairs the chain-cap pairing regression — the true, low-weight but
mate-concordant chain the cap would otherwise drop — and is included for both non-meth and `--meth`
`--fast` (see
[Settings profiles → `--extend-mate-concordant`](../best-practices/settings-profiles.md#mate-concordant-chain-retention---extend-mate-concordant)).

`--fast` keeps the default's mate-rescue method, exact rescue pruning, which gives the same rescue
results as the full-window SW (it still caps the rescue rounds with `-m 10`). Earlier releases also set `--rescue-kmer=6` here. That was a
speedup against unpruned rescue, but a non-zero K turns pruning off, and against pruning the
K-mer band is slower and changes output. Dropping it
([#1029](https://github.com/fg-labs/bwa-mem3/issues/1029)) made `--fast` faster on every measured
tier and moved its output toward the default's. On hg38 5 M-pair slices (WGS: HG00096, 2×150 bp;
WES: HG00100, 2×76 bp; EM-seq: an EM-seq library under `--meth`), `-t 16`, clang 19, 5
interleaved reps (3 for EM-seq), alignment CPU fell 2–6 % on WGS, 7–11 % on WES and 0.5–8 % on
EM-seq on AMD Zen 3 (AVX2), AMD Zen 4, Intel Sapphire Rapids and AMD Zen 5 (AVX-512BW) and AWS
Graviton4 (NEON), with peak RSS within 1.3 %. Not all of that is pruning: on Zen 5 at the
AVX-512BW tier x86 `--meth` pruning is off by default, so its EM-seq gain (8.3 %) comes from
dropping the band alone (rescue there runs the banded pass 1 and full-window kswv instead). A
net 96 more WGS reads and 467 more WES reads map, and 4,062 more WGS pairs and 2,492 more WES
pairs are proper, with 0.2 % of WGS primary records changed; the output is the same on every
tier.
Pass [`--rescue-kmer`](#--rescue-kmerk----rescue-band-int--banded-mate-rescue-opt-in-not-byte-identical)
explicitly to get the K-mer band back.

The exception is `--meth-context cpg`, where `--fast` keeps `--rescue-kmer=6` and its output is
unchanged from earlier releases. cpg is the one setup where rescue gets neither exact pruning nor
the `--meth` pass-1 band, so without the K-mer band every rescue runs the full-window SW. The
anchor scan it saves costs about the same on every tier, but the full-window kernel is ~2.4× more
expensive per cell on NEON (16 8-bit lanes) than at AVX-512BW (64 lanes). On TAPS-like reads from
the WGS slice (`--meth=taps --meth-context cpg`), dropping the band cost Graviton4 10.3 % CPU
(9.5 % wall) and gained Zen 4 0.4–0.9 %, so `--fast` keeps it there, the same on every tier. An
explicit `--rescue-kmer=0` still turns it off.

`--fast` also flips one lever that has **no flag of its own**: the sort that orders alignment
regions by reference end position before the order-sensitive dedup/patch pass. The default
build uses bwa-mem2's comparator — a partial order on the end position alone — and reproduces the
permutation bwa-mem2's unstable introsort leaves, and so its dedup outcome, exactly. `--fast`
switches to a strict total order (end position, then start, score and query start) under pdqsort,
which can resolve equal-end-position ties differently. The two orderings only diverge when the
strict order's deterministic result differs from the permutation that unstable sort leaves;
because bwa-mem2's output is defined by that permutation, a strict total order and exact
bwa-mem2 parity cannot both hold in general. The
effect is confined to reads carrying several regions that end
at the same reference base, and it surfaces as different `XS`/MAPQ and occasionally a different
primary or supplementary record. Runs report the lever as `alnreg-sort=fast` on the audit line
below.

The lever is no longer worth much speed. The default path only needs the unstable introsort when
the comparator actually sees a tie — with no tie the ordering is unique, so pdqsort's result is
what introsort would have produced — and ties occur on under 1% of calls. Detecting them costs a
save-copy and a linear scan, which leaves the bwa-mem2-compatible default within ~0.7% of the
strict-total-order path on 5M HG00096 WGS pairs (arm64/NEON, `-t 16`, 5 interleaved reps), at or
below this benchmark's run-to-run spread.

Under `--meth` it additionally sets `-s 2` (light Pass-2 re-seeding) and lowers the chain cap to `10`.
Earlier releases used `-s 0` (no re-seed), which inflated
MAPQ on bisulfite reads; `-s 2` recovers the MAPQ/placement at nearly the same speed
(see [Settings profiles → Pass-2 re-seeding](../best-practices/settings-profiles.md#pass-2-re-seeding-under---meth--s-2)).

Each lever is applied only if you did not set it explicitly, so explicit flags
win where applicable (`--fast -m 30` keeps `-m 30`; `--fast --max-extend-chains 8`
keeps `8`); `--smem-dedup` is always enabled and
cannot be opted back out of once
`--fast` is set. Output is **not**
byte-identical to the default; the accuracy cost of each lever is characterized in
[Settings profiles](../best-practices/settings-profiles.md) and is confined to
the already-low-confidence tail. `bwa-mem3 mem` prints the resolved preset to
stderr (`[M::main_mem] --fast: ...`) so runs are self-documenting. The line also
records the resolved rescue state: `--rescue-kmer=0` (`=6` under `--meth-context cpg`) unless
you set an explicit K, and `--rescue-skip` when given.

### Methylation (`--meth`)

#### `--meth` — enable bisulfite alignment mode

Activates bisulfite alignment: each read is projected (R1 `C→T`, R2 `G→A`) to find
seeds in the converted `.meth` seed index, then extended and scored against the
**original** 4-letter reference, with inline meth post-processing (Bismark
`XR:Z`/`XG:Z`/`XM:Z`, opt-in chimera QC). The reference must have been indexed with
`bwa-mem3 index --meth`.

Requires a [directional library](../methylation/overview.md#library-orientation).

An optional chemistry selects the `XM:Z` call polarity and the scoring default:
`--meth` / `--meth=emseq` for bisulfite and EM-seq, `--meth=taps` for TAPS, and
`--meth=5base` for Illumina 5-base (the TAPS chemistry; see
[Illumina 5-base libraries](../methylation/5base.md)). Write it with `=`.

`--meth` does not choose an output format: records are SAM text by default and BAM
under `--bam`, the same rule as without `--meth`. Both containers serialize the same
`bam1_t` and differ only in the `htsFile` mode string, so the two decode to identical
**records** — headers differ in the `@PG` `CL:` field, which records the invoking
command line. A regression script pins record and (`CL:`-stripped) header equality on
the committed phiX fixture in single-end and paired-end layouts. (Through 0.7.x
`--meth` forced `--bam`; add `--bam` to any script that depended on that.)

Pass the original FASTA prefix as `<idxbase>` (e.g. `ref.fa`); the `ref.fa.meth.*`
seed index alongside it is found automatically. A legacy bwameth `.bwameth.c2t`
index is not used directly — rebuild with `index --meth` (see
[Migrating from bwameth.py c2t](../methylation/external-c2t.md)).

See [Methylation Reference](../methylation/overview.md) for the full treatment.

#### `--meth-scoring {collapsed|genomic|neutral}` — bisulfite/TAPS scoring model

Selects how the 4-letter matrix treats converted bases. `genomic` (the
`--meth`/`--meth=emseq` default) frees only the conversion direction scored as
a full match, keeping real variants as mismatches (variant-aware: variants outside
the conversion direction count toward `NM`, keeps `-B 4`); `collapsed` (opt-in)
frees C↔T and G↔A both ways (bwameth-compatible placement, sets `-B 2`); `neutral` (the
`--meth=taps` / `--meth=5base` default) frees only the conversion direction but scores it `0` —
tolerated, not rewarded — best for the sparse conversions of TAPS (keeps `-B 4`;
variants count toward `NM` as in `genomic`). Do not use `neutral` with EM-seq /
bisulfite: its dense conversions cost short reads their placement, and a warning is
printed ([why](../methylation/flags.md#--meth-scoring-collapsedgenomicneutral)). In both, a genuine variant in
the conversion direction itself (a C→T at a reference `C`) shares the freed cell
with a conversion and is not counted in `NM`; under `--meth-context cpg` that holds
only at a CpG, and a C→T at any other `C` counts
([why](../methylation/overview.md#which-real-variants-stay-visible)). Only meaningful
with `--meth`.
See [Flags → --meth-scoring](../methylation/flags.md#--meth-scoring-collapsedgenomicneutral).

#### `--meth-mapq {conversion-blind|scoring}` — methylation-independent MAPQ

`conversion-blind` (the default for `--meth`/`--meth=emseq` with `genomic` scoring) caps each
record's MAPQ at an estimate of the MAPQ it would get with the mirror cell (reference `T` × read
`C`, reference `A` × read `G`) free, at the same penalties (the alignments this run found,
repriced on their genomic gap placement), so a retained methylated `C` does not make a short read
look unique and a MAPQ filter does not select methylated molecules. Placement and CIGAR are
unchanged, as is every other tag except the MAPQ that `MQ:i` and `SA:Z` repeat, which follows the
capped MAPQ; a lowered record keeps its uncapped MAPQ in `YQ:i`. `scoring` restores the
uncapped MAPQ, and is the default (and the only value accepted) for `--meth=taps`, `--meth=5base` and
`--meth-scoring neutral`; under `collapsed` the two are the same. Only meaningful with `--meth`.
With `--alt-project`, repricing uses the source paths before independent
projection and selection, rather than the regenerated primary alignment; see
[methylation ALT projection](mem-alt-project.md#methylation-alt-projection).
See [Flags → --meth-mapq](../methylation/flags.md#--meth-mapq-conversion-blindscoring).

#### `--meth-mapq-max-len INT` — read length the conversion-blind MAPQ applies to

`conversion-blind` caps only reads of at most `INT` bases; for a pair, both ends are capped when
either end is that short. Longer reads keep the `scoring` MAPQ, which saves CPU but leaves a small
bias at CpGs in repeats. `0` (the default) caps every length. Requires `--meth`.
See [Flags → --meth-mapq-max-len](../methylation/flags.md#--meth-mapq-max-len-int).

#### `--meth-context {all|cpg}` — where a conversion is free

`all` (the default for every chemistry) frees the conversion at every reference
`C`. `cpg` frees it only at a CpG, so a C→T at a non-CpG `C` scores as a mismatch
and counts toward `NM`; `XM:Z` is unchanged. Requires `--meth=taps` or
`--meth=5base` and a `--meth-scoring` other than `collapsed`; any other
combination is an error. Alignment records with `all` are byte-identical to
omitting the option; only the `@PG` `CL:` record differs, because it records the
flag. On the 2×150 bp 5-base set, `cpg` adds 5–7 % wall time on x86 (AVX-512BW)
and 7–9 % on arm64 (NEON); see
[the measurements](../methylation/5base.md#choosing---meth-context-cpg) for the
hosts and thread counts. The default stays `all` for now;
see [Illumina 5-base → Choosing --meth-context cpg](../methylation/5base.md#choosing---meth-context-cpg)
for the accuracy trade-off and
[Flags → --meth-context](../methylation/flags.md#--meth-context-allcpg).

#### `--meth-tags SPEC` — select which Bismark tags are emitted

`all` (default), `none`, a comma-separated inclusion list (`XR,XG`), or
`^`-prefixed exclusions (`^XM`). Inclusion and exclusion forms cannot be mixed.
A deselected tag is not computed, so `^XM` skips the per-read methylation-call
pass as well as its bytes — `XM:Z` is a read-length string and is ~33% of the
BAM. Keep it for Bismark-family tools; drop it for MethylDackel/biscuit, which
recompute from the reference. Only meaningful with `--meth`.
See [Flags → --meth-tags](../methylation/flags.md#--meth-tags-spec).

#### `--set-as-failed {f|r}` — strand QC-fail flag

Forces the QC-fail bit (`0x200`) on all alignments to the forward (`f`) or
reverse (`r`) bisulfite strand. Used when one strand is known to be
unreliable for a given library preparation. The `0x200` then spreads to every
other record of the same template (from the same input read or pair: the mate
and any split or secondary hits), and `0x2` is cleared on all of them, so a
pair with one end on the flagged strand is no longer a proper pair.
See [Flags → --set-as-failed](../methylation/flags.md#--set-as-failed-fr).

#### `--chimera-qc` — opt in to bwameth.py-style chimera heuristic

Off by default (matches Bismark, which has no equivalent heuristic).
When set, mapped records whose longest M/=/X CIGAR run is less than 44 % of
the read length get `0x200` set, `0x2` cleared, and MAPQ capped at 1.
It does not enable [unsupported library orientations](../methylation/overview.md#library-orientation).

### Threading

#### `-t INT` — number of threads

Number of worker threads. Defaults to 1, maximum 256 — a representable integer
value above 256 is clamped to 256 (with a warning) rather than rejected, since
the per-thread profiling arrays are sized to that maximum. A value outside the
signed 32-bit `int` range (e.g. `2147483648`) is rejected as a parse error, and
a value of zero or below floors to 1. Set to the number of physical
cores available to this job. Scaling is workload-, hardware-, and storage-dependent.
Measure representative input on the target host to select a thread count. See the threading guide
for measured guidance and per-machine recommendations.

See [User Guide — Threading and resource use](../user-guide/threading.md) for
guidance on thread counts at various machine sizes.

Disk index loading and process-private seed-jump-table construction use up
to `-t` workers, capped at 4 on AMD Zen 3 (CPUID family 19h, models 00h-0Fh
or 20h-5Fh) and 8 elsewhere, including unknown CPU identities. The same cap
applies when an attached index builds the jump table (a segment staged without
it) or copies the staged one into private memory. The table's default depth
grows with the reference: on hg38 it is 358 MB per process (89.5 MB on chr21,
22.4 MB on E. coli), except an attached index that reads the staged table in
place (see [`shm`](shm.md#no-flags-idxbase--stage-an-index));
`BWA3_BWTSEED_JUMP=<n>` selects a depth (see
[Performance → Seed jump table](../whats-different/performance.md#seed-jump-table-pr-672)).
`BWA3_LOAD_THREADS=<n>` overrides the worker limit on any host: a positive
decimal integer above 64 is clamped to 64. An unset or empty value leaves
the default unchanged; a malformed or non-positive value produces a diagnostic
and is ignored. The override can exceed `-t`.

A successful disk `--huge-pages` allocation lets the occurrence-table read or
conversion use all `-t` workers (up to 64), unless a valid
`BWA3_LOAD_THREADS` override sets their limit. Other arrays and the jump table
keep the ordinary limit. If the allocation falls back to ordinary pages,
the occurrence table also keeps that limit. At `-v 3` and above,
`[M::load_index] index load worker limits:` reports the ordinary-array,
occurrence-table and jump-table limits for disk loads, or just the jump-table
limit for an attached index, together with their source. A jump-table limit
of zero means no jump table was built, or that an attached index reads the
staged table in place (its `* seed jump table ... attached from shm` line says
which). The verbosity-four phase report
uses `ordinary_threads`, `occurrence_threads` and `jump_threads` for these
limits (only `jump_threads` for an attached index). A small input can use fewer
workers than its limit. These settings change index-loading and jump-table
parallelism, not alignment records.

With more than one pipeline thread (`-t 2` and up, unless `-1` asks for
single-threaded I/O), SAM text output is streamed: while a batch's last compute pass is still running, the records of
the reads it has finished are written in order, so most of a batch's output has
left by the time the batch is done. The output is byte-identical either way.
Without streaming, the last batch's whole output is written after the compute
has ended, which is all of the output for a one-batch input and is paced by
whatever reads the output (a pipe into another tool, for example). Uncompressed
BAM output (`--bam=0`, the default `--bam` level) streams only the last batch,
the one whose read reached the end of the input: earlier batches' writes already
overlap the next batch's compute. Streaming preserves record order and BAM
encoding, so it changes when bytes are written, not which bytes are written;
byte identity follows from that construction, on any host.
`test/regression/thread_determinism.sh` compares streaming on/off output byte
for byte, paired and single-end, including sliced cohorts and exact batch
boundaries, on a simulated chr22 fixture; `test/regression/stream_output_order.sh`
checks that streaming actually engages (every batch writes early) and keeps
batch order under a delayed write step. Both run on GitHub-hosted
`ubuntu-24.04` x86-64 runners, in CI jobs built `arch=avx2` with clang 19. The
kernels dispatch at run time to the highest tier the runner's CPU supports
(AVX2 or AVX-512BW), and the CI log does not record which tier ran or which
CPU model the runner had. No CI job runs them on arm64. That is the tested
envelope, not a limit on where byte identity holds.

For uncompressed BAM, not every last batch streams (SAM text streams every
batch, so this does not apply to it): when the input ends exactly where a full,
unsliced batch is satisfied, end of input only shows on the next (empty) read,
so that last batch is not recognised and is written as before. With a near-full
last batch on a 4.2M-pair WGS input (HG00096, 2x150 bp, hg38), clang 19.1.7,
NEON, 6 interleaved rounds per host, streaming cut wall time by 5.2% at `-t 64`
on a 64-vCPU Graviton4 (m8g.16xlarge, arm64) and by 1.8% at `-t 16` on a 16-vCPU Graviton4
(m8g.4xlarge). A last batch is about half full on average, so we estimate about
half of that on a typical input (an estimate from last-batch fullness, not a
measurement). Compressed BAM (`--bam=1..9`) is not streamed: at `--bam=6` and
`-t 64` on m8g.16xlarge the BGZF deflate pool was still busy with the previous
batch for the whole last pass, and streaming measured no wall-time change. The
gate is the level, not `--bam-threads`. `--meth` and `-p` are not streamed.
`BWA_MEM3_STREAM_OUTPUT=0` turns streaming off (SAM text and `--bam=0` alike),
for A/B timing; `1` or an empty value keeps the default, and any
other value is reported on stderr and ignored. `BWA_MEM3_STREAM_STATS=1` prints,
for each batch that streams (every batch for SAM text, the last batch at
`--bam=0`), how many of its reads were written early (`[0000] stream_output: N
of M reads written early`); measurement only, the output is unchanged.

SAM text goes out through a 1 MiB output buffer instead of the C library's
default (4 KiB for a file or a pipe), so each `write(2)` carries up to 1 MiB.
Streaming runs on one thread, and with 4 KiB writes it fell behind the faster
SAM pass, so a larger share of each batch's records stayed in memory until the
batch's write step. On a 2x150 bp chr21 sample at `-t 8` (clang 19, each host's
default SIMD tier: AVX-512BW on Zen 4 and Sapphire Rapids, AVX2 on Zen 3, NEON
on Graviton4) the larger buffer raised the share of reads written early from 44%
to 66% (Zen 4), 65% to 71% (Sapphire Rapids), 38% to 59% (Zen 3) and 87% to 96%
(Graviton4), cut peak RSS by 0.07 GB (Zen 4) and 0.11 GB (Zen 3), and cut CPU
time by 0.3–2.7% on all four (about 1.2 s less system time on x86).
`BWA_MEM3_OUT_BUFFER` sets the size in bytes: `0` keeps the C library's buffer
(htslib's, under `--meth`), and any value from 4096 to 268435456 is used as
given; the default is 1048576 (1 MiB). Any other value is reported on stderr and
the default kept. Plain SAM to a terminal keeps the C library's line buffering.
The output is byte-identical at any size. `--meth` SAM text, which htslib writes
(also in 4 KiB pieces by default), gets the same buffer, except on a terminal,
where it keeps htslib's own buffer, which is not flushed at each newline;
`--meth --bam` keeps htslib's.

### Memory

#### `--huge-pages` — put the index on 1 GB huge pages (Linux, opt-in)

Map the FM-index occurrence table on explicit
**1 GB huge pages** from the host's hugetlb pool, to cut data-TLB page walks in
seeding. The suffix-array samples stay on the default pages. hg38 needs 6 free
1 GB pages, and a `--meth` index about twice that. A table of 512 MiB or less (a
small genome) stays on the default pages, since rounding it up to a whole 1 GB
page would more than double it. **Safe by default:** when the pool is missing or
has too few free pages, a process limit (`RLIMIT_AS`, `vm.max_map_count`) refuses
the mapping, or its pages cannot be faulted in, the table uses the default pages
and a one-line `[M::]` note says so. If the default allocation also fails, the run exits with an allocation error. No effect on an index attached from shared memory (`bwa-mem3 shm`), which
lives in the shared segment; an `[M::]` note says so. To put a staged index on
1 GB pages, stage it with
[`shm --huge-pages`](shm.md#--huge-pages--stage-the-index-on-1-gb-huge-pages-linux-opt-in).

Requires 1 GB hugepages reserved on the host
(`echo N | sudo tee /sys/kernel/mm/hugepages/hugepages-1048576kB/nr_hugepages`).
**Linux 5.14 or later** (the pages are faulted in with `MADV_POPULATE_WRITE`; on
an older kernel the table falls back). The **alignment records are
byte-identical** — page size does not affect alignments; only the `@PG` record
differs, since its `CL:` field records the `--huge-pages` flag. On hg38 WGS (5 M pairs), `-t 16`, warm page cache, x86-64 AVX-512BW and AVX2, it measured about 0.7 % faster on Intel Sapphire Rapids and within run-to-run noise on two AMD Zen 4 instances (one other measured 0.6-1.1 % slower); measure on your own host before relying on it (see [Measured effect](../user-guide/allocator.md#measured-effect)). See
[Memory allocator → Large pages for the index](../user-guide/allocator.md#large-pages-for-the-index-linux-deployment-lever)
for reservation, verification and the measurement conditions.

#### `--low-memory` — the smallest-memory index (opt-in)

`--compact-occ` plus a **text-sampled suffix array**: instead of the index file's
row samples (one suffix-array value per 8 BWT rows, 3.3 GB on hg38), the
suffix-array values of the rows whose value is a multiple of 16, read from
`<idxbase>.tsa16` (1.8 GB in memory on hg38, built once by
[`bwa-mem3 tsa16`](tsa16.md) or [`index --low-memory`](index-cmd.md#--low-memory--also-write-idxbasetsa16)).
The marks that say which rows are sampled fit in the compact checkpoints, which
for this read their counts once per 128 rows instead of once per 64. The row
samples are then not loaded at all.

Against `--compact-occ`:

- **Memory:** the suffix-array samples take 1.8 GB instead of 3.3 GB on hg38, so the
  index holds about 1.5 GB less, on top of the compact checkpoints' saving.
- **CPU time:** more. Occurrence counts cost the same as with `--compact-occ`; the
  extra CPU comes from the suffix-array walk, which is a little longer, with one more
  dependent load at its end: a
  text-sampled walk ends within 15 LF steps (7.5 on average), while a walk to a row
  sample every 8 rows takes about 7 on average but has no such bound. **Off by default.** This is a memory/runtime trade-off,
  not a speedup; measure on your workload and host before choosing it.
- **Output:** the design contract is **byte-identical alignment records** to the
  default and to `--compact-occ`, with and without `--compat=bwa-mem2`, when both runs
  use the same suffix-array sampling; only `@PG CL` differs. The text-sampled walk
  returns the same suffix-array values as the row samples (`bwa-mem3 tsa16 --verify`
  checks every row), and under `--compat=bwa-mem2` it reproduces the disk index's
  sample rate. A `--low-memory` run that attaches a default-layout index staged with a
  denser table (`shm -u`) can report other coordinates under `--compat=bwa-mem2`, as
  [`--compact-occ`](#--compact-occ--hold-the-occurrence-checkpoints-in-half-the-memory-opt-in)
  describes.

The contract was checked on an Apple M2 Max host (macOS, arm64, NEON runtime, Apple
clang 21): chr21 (200,000 real 150 bp pairs, paired-end and single-end; simulated
250 bp and 100 bp reads, paired-end and single-end; short reads with N's near their
start), E. coli and phiX pairs, and `--meth` reads on chr21, E. coli and phiX, each
with `--low-memory` and with `BWA3_LOW_MEMORY=1`, at the defaults, `-t 1`,
`--compat=bwa-mem2` and with the SA lane schedules, `--ks-dedup` modes, seed jump
table and right-to-left start varied, against the default layout's records. This is
fixture-based correctness evidence on one host and SIMD tier, not exhaustive
validation across inputs, hosts or tiers.

`<idxbase>.tsa16` must be present and match the index: if it is missing, truncated,
or stale (built from another index, e.g. before a rebuild), `mem --low-memory`
loading the index from disk exits with an error naming the command that builds it
(an attached staged index does not read it), after reading the
`.bwt.2bit.64` header and before its large arrays. The file is bound to the
index's checkpoints and to a hash of the whole `<idxbase>.pac` (the reference text
its suffix-array values point into), so a file left over from another reference is
refused even when the two indexes have the same size and base counts. Its header also
holds a checksum of its marks, its values and its `--compat=bwa-mem2` thresholds,
checked as they are read, so a corrupted file fails the load (and
`shm --low-memory`'s stage) instead of moving reads; a staged copy was checked when
it was staged and is not checked again at attach.
`bwa-mem3 index --force` removes an old `<idxbase>.tsa16` once the new index is
written, and `bwa-mem3 re-sa` (a new row-sample rate over the same BWT and text) keeps
it valid.

These checks read the whole `<idxbase>.pac` and hash the marks and values on the
load's threads. Measured on an Apple M2 Max (macOS, arm64, warm page cache), the
hashing of hg38's 0.80 GB `.pac` takes about 0.03-0.05 s wall with 4-16 threads (0.3
s of CPU), and of 1.8 GB of samples about 0.05-0.1 s; on chr21 a one-read
`mem --low-memory` start showed no measurable wall change (+7 ms CPU).

With `--meth`, the seed index needs its own `<idxbase>.meth.tsa16`. **On a
human-scale genome the `--meth` seed index cannot have one:** a base (A, and T)
occurs 2^32 times or more in it, which the paired counts cannot hold, so
`mem --meth --low-memory` is refused there (`index --meth --low-memory` writes
`<idxbase>.tsa16` for the plain index and says it skips the seed's). Any index
where one base occurs 2^32 times or more, or with more than 2^36 rows, is refused.
The refusal (from `mem`, `shm --low-memory`, `tsa16` and `index --low-memory`) says what
saves memory instead: `--compact-occ`, after `bwa-mem3 re-sa -u 4` on that index unless
its suffix array is already sampled one row in 16 or coarser. See
[Methylation runs on a human-scale genome](../low-memory.md#methylation-runs-on-a-human-scale-genome).

`BWA3_LOW_MEMORY=1` selects the same mode (a value starting with `1`), with no change
to `@PG`; `0` or empty leaves it off, and any other value is reported once with
`[W::low_memory_env] ignoring BWA3_LOW_MEMORY="…" (not 0 or 1)` and leaves it off.
Only `mem` reads the variable, as it does `BWA3_COMPACT_OCC`. `BWA3_LOW_MEMORY=1`
takes precedence over `--compact-occ` and `BWA3_COMPACT_OCC=1` (the low-memory layout
includes the compact one), so such a run needs `<idxbase>.tsa16`. When the mode is
requested, `mem` says so on stderr before the index loads:
`[M::main_mem] low-memory index: compact checkpoints + text-sampled suffix array (--low-memory)`,
or `(BWA3_LOW_MEMORY)` when the variable requested it.

As with `--compact-occ`, the flag and the variable choose the layout of an index
loaded from disk: an index staged in shared memory is attached in the layout it holds
(default, compact, or low-memory from
[`shm --low-memory`](shm.md#--low-memory--stage-the-low-memory-layout)), whatever was
requested, and `<idxbase>.tsa16` is then not read. When the staged layout is not the
one requested, a `[W::load_index]` line names both and how to restage; with no layout
requested, attaching a low-memory segment prints
`[M::load_index] the index staged in shared memory holds the low-memory checkpoint layout …`.

#### `--compact-occ` — hold the occurrence checkpoints in half the memory (opt-in)

*Introduced in [PR #830](https://github.com/fg-labs/bwa-mem3/pull/830), which records
the historical measurements.*

Hold the FM-index occurrence checkpoints in a 32-byte compact layout instead of
the index file's 64-byte records: two bit planes of the base codes and 32-bit
counts per 64 BWT rows, converted while the index loads. This halves the storage
for the checkpoint records, not the whole index or the process's peak RSS.
**Off by default.** This is a memory/runtime trade-off, not a universal speedup;
measure on your workload and host before choosing it. For when to choose it, see
[Running in low memory](../low-memory.md).

The design contract is **byte-identical alignment records** for the same reads
and run settings when both runs use the same suffix-array sampling (under
`--compat=bwa-mem2` the coordinates can depend on it; see below). The compact
layout losslessly represents the same occurrence counts and bases, including
sentinel handling; it changes the representation, not the alignment policy.
With the flag, only the `@PG` `CL:` field differs because it records the flag.

The retained correctness run of `test/regression/compact_occ_byte_identity.sh`
passed compact/default comparisons on a macOS arm64 host (NEON runtime,
clang 21.0.0; CPU model not recorded). It used generated reads from a synthetic
multi-contig reference with repeats and phiX: 150 bp paired-end reads at `-t 1`
and `-t 4`, 150 bp single-end reads at `-t 4`, 2-3 kb reads at `-t 1`, and
100 bp sentinel-reaching reads at `-t 1`. The script also checked
`--compat=bwa-mem2` for paired-end and sentinel-reaching reads, and `--meth` for
paired-end and single-end reads. It supplied no `-K` override (default batching)
and excluded `@PG` from comparisons. This is fixture-based correctness evidence,
not exhaustive validation of the contract across inputs, hosts or SIMD tiers.
The historical performance comparisons linked in PR #830 did not stamp their
runtime SIMD tiers; they do not establish an all-host/all-tier no-harm result.

The index files are unchanged. `BWA3_COMPACT_OCC=1` selects the same layout
with no change to `@PG`. Only the first character is parsed: a value starting
with `1` enables it; unset, empty, or a value starting with `0` leaves it off
(`1x` enables it and `0x` leaves it off). Any other first character (`yes`,
`false`) is reported once per process with `[W::compact_occ_env]` and ignored.
`--compact-occ` enables the compact disk layout regardless of the variable.
`mem` reads and validates the variable even when that flag is present, so a
malformed value still produces the warning. A valid value starting with `0`
explicitly requests the default layout; unset, empty or invalid values do not
make an explicit layout request.

Only `mem` reads the variable: `index`, `shm` and the `fmi_seed_api.h` facade
use their explicitly selected layout. When the compact layout is requested,
`mem` says so on stderr before the index loads:
`[M::main_mem] occurrence checkpoints: compact layout (--compact-occ)`, or
`(BWA3_COMPACT_OCC)` when the variable requested it; a staged index can still
override it, as below.

The flag and the variable choose the layout of an index loaded from disk. An index
staged in shared memory holds one layout (`bwa-mem3 shm --compact-occ` stages the
compact one), and `mem` attaches it in that layout whatever was requested: the
alignment records are the same either way, and attaching saves the load. When the
staged layout is not the one requested, `mem` says so and how to restage:
`[W::load_index] the compact checkpoint layout was requested (…), but the index staged
in shared memory holds the default one, which this run uses instead …`. With no
layout requested, attaching a compact segment prints
`[M::load_index] the index staged in shared memory holds the compact checkpoint layout …`.
Advice to restage in the compact (or low-memory) layout keeps `--meth` and
`--huge-pages`, if used, puts `--compact-occ` in place of any `--low-memory` (or the
reverse), and drops `-u`, which `shm` refuses with either; advice to restage in the
default layout drops `--compact-occ` and `--low-memory`.
`--huge-pages` applies to the compact table as it does to the default one.

Under `--compat=bwa-mem2`, coordinates can depend on the suffix-array sample
rate: an LF walk that reaches an unsampled sentinel drops its accumulated
offset. A denser table staged with `shm -u` may stop that walk at a sampled row
instead, so a run attached to that stage can report different coordinates from
a run that loads the sparser disk table (with no index staged). This is existing
sample-rate behavior and does not depend on the checkpoint layout: `--compact-occ`
alone does not select the disk table, since a run that requests it still attaches
a staged default-layout index, `-u` table included, like a default run.

The conversion reads the checkpoint file with the index-load workers (up to 8 by
default, `BWA3_LOAD_THREADS` to change it; with `--huge-pages` up to `-t`, at most
64), each on its own file descriptor. If a worker cannot reopen the file, it shares
the first one, and
`[W::cp_load_from_file] could not reopen … for N of M index-load workers; they share one descriptor …`
says so (M counts the workers besides the first, which always uses the shared
descriptor): the load remains correct, but sharing can slow it on filesystems or
object-store mounts that track sequential read-ahead per open handle.

A corrupt checkpoint record (a row with two bases, a row other than the sentinel
with none, a count out of range, or counts that are not the running totals: zero in
the first record, in every other the previous record's counts plus its rows of each
base, and after the last record the reference's base totals) stops the load with `FMI index: a checkpoint is not one-hot or out of
range, or its counts are not the running totals`.

#### Transparent huge page fallback warning (Linux)

Not a flag: on Linux, `mem` samples `/proc/self/smaps` after output batches 1, 2,
4, 8, … and prints a two-line `[W::]` warning on stderr, at most once per run,
when at least 1 GiB (and 4 %) of the memory the kernel would back with
transparent huge pages (THP, 2 MB) is on 4 KB pages instead, typically because
host memory was full of page cache or fragmented, in a process with ≥ 4 GiB of
anonymous memory. Memory the kernel would not back with THP (under `madvise`,
memory that was never advised) does not trigger it. Two variants report THP set
to `never` and THP disabled for the process. The check is stderr-only and never
changes the output.

```text
[W::main_mem] 3.3 GiB of 22.5 GiB of THP-eligible anonymous memory is on 4 KB pages, not transparent huge pages (typically because host memory was full of page cache or fragmented); on human WGS this costs on the order of 1% wall time per GiB.
[W::main_mem] start with free memory (e.g. drop the page cache) or run in a memory-limited cgroup; see docs/src/best-practices/optimization-checklist.md, "Keep transparent huge pages working".
```

What it counts, its costs and timings, when it is skipped and how to fix the
host are in
[Optimization checklist → Keep transparent huge pages working](../best-practices/optimization-checklist.md#9-keep-transparent-huge-pages-working-linux).

### Supplementary MAPQ rescoring

#### `--supp-rep-hard-cap INT` — cap MAPQ for repetitive supplementary alignments

Forces MAPQ=0 for supplementary alignments whose chain contains any seed with
at least `INT` occurrences in the genome. This targets supplementary
alignments anchored in repetitive regions that upstream MAPQ scoring may
overestimate. `0` disables the cap (default). Typical values are 5–20; lower
values are more aggressive. Primary alignment MAPQ is unaffected.

#### `--proper-pair-from-emitted` — derive FLAG `0x2` from the emitted alignment

Derives the proper-pair `FLAG` bit (`0x2`) from the alignment bwa-mem3 actually
emits (`a[which]`) rather than from the top-scoring region (`a[0]`).

**bwa and bwa-mem2 both use `a[0]`**, even when the record they emit is
`a[which]` — so this flag deviates from *both* upstreams, and is a **hard error**
combined with [`--compat`](#--compattarget--byte-identical-output-for-another-aligner)
(overridable via `--compat-allow-divergent`).

**It has no effect on alignment output unless the index carries a `.alt`
sidecar** (the `@PG` `CL:` field records the command line either way, so that
one record always reflects the flag). The two
derivations differ only when the top region scores below `-T` and the first ALT
region clears it, which requires the read to have ALT hits; without a sidecar
`is_alt` is never set and the branch is unreachable.

This was bwa-mem3's default until
[#362](https://github.com/fg-labs/bwa-mem3/issues/362), which found it moved
`0x2` on 3,013 of 10,134,006 records on a 5 M-pair WGS slice (HG00096, GRCh38
with the standard `.alt`), measured on an AWS c6a.4xlarge host (AMD EPYC Milan,
x86_64, AVX2 tier) — all on decoy and ALT/HLA contigs, none on the primary
assembly. Because `0x2` is aligner-defined,
the drop-in path now takes upstream's answer and this became opt-in. See
[Correctness fixes → Proper-pair flag](../whats-different/correctness.md).

### Tie-breaking

#### `--tie-break STR` — what seeds equal-score tie-breaks

When a read has several alignments with the same score, or a pair has several
equally good pairings, one is chosen by hashing an id. That choice decides which
region is primary (and so, for a split read, which segment is primary and whether
a supplementary record is emitted) and which pairing is emitted. `STR` picks the
id:

- **`index`** (default) — the read's position in the input: the read index for
  single-end, the pair index for paired-end. This is what bwa and bwa-mem2 do, so
  the default makes the same choices as they do, except on `-p` input that mixes
  pairs and single reads (below). The position comes from a counter over
  the whole input, so `-K` and `-t` do not change it, but the same read can land on
  a different copy of a repeat when the input is reordered, subset, or sharded:
  realigning a subset of reads does not reproduce their tied placements from the
  full run. With `-p` input that mixes pairs and single reads, the position counts
  templates, a pair or a single read each. bwa and bwa-mem2 number each batch's
  single reads before its pairs there, so their ids depend on `-K`; `--compat`
  keeps that numbering. See
  [Correctness fixes](../whats-different/correctness.md#smartpe-template-ids).
- **`name`** — a hash of the read name. A read then makes the same choice wherever
  it sits in the input: reordered, subset or sharded input places it identically.
  Both mates share a name (a trailing `/` and digit is stripped on input), so a
  pair's pairing choice does not depend on its position either. Each mate's own
  primary is still seeded with its slot in the pair, so swapping the R1 and R2
  files can move mates that do not form a pair.

Scores are not changed: the option only picks among alignments, or pairings, that
tie. What the pick decides can still differ from the default's choice, in the same
way it already differs between two input orders under `index`:

- for a pair, the emitted pairing's mates can individually differ in `AS`, MAPQ
  and the proper-pair flag, since pairings tie on the pair's total score;
- for a split read whose segments tie, which segment is primary decides the
  primary's MAPQ and caps the supplementary's at it;
- when equal-score regions overlap only partly, which one sorts first decides
  whether a supplementary record is emitted at all.

Reads whose names occur more than once with different sequences (not a normal
FASTQ) simply share a seed.

Paired-end output also depends on the insert-size distribution, which bwa-mem3
estimates per batch (as bwa and bwa-mem2 do), so for output independent of how
the input is batched, fix the distribution with
[`-I`](#-i-floatfloatintint--insert-size-distribution) or
[`--insert-size-file`](#--insert-size-file-file--insert-size-distribution-from-pestat)
as well. With either, the auto mate window of `--fast` and
`--extend-mate-concordant` uses its FR bound from the first batch on, whether or
not that batch is read in slices; with a file in which FR is not estimated (an
RF-only library, say) there is no FR bound, and the window uses its fallback for
every batch, which likewise does not depend on the batching. Without either, that
window uses the fallback until the first successful insert-size estimate, so it
depends on how the input is batched. Single-end output needs nothing else.

`name` deviates from both upstreams, so it is a **hard error** with
[`--compat`](#--compattarget--byte-identical-output-for-another-aligner)
(overridable via `--compat-allow-divergent`). When on, the startup log says
`tie-break: name`.

### Debug

#### `-k INT` — minimum seed length

Minimum exact-match seed length. Shorter seeds increase sensitivity but raise
runtime. The default (19) is calibrated for 100–150 bp Illumina reads. Must be
an integer in 1..65535; `0`, a negative value, a larger value or a token that
is not a complete integer is rejected at parse. `-k` times `-A` is also the
mate-rescue score threshold, which must not exceed 65535 either (at `-A 127`,
`-k` up to 516).

#### `-w INT` — band width

Band width for the banded Smith-Waterman extension. Wider bands can recover
alignments with long indels at greater CPU cost. Accepts an integer in
`0..536870911`; a negative band, a value above that bound (where the widened
band `4 * w` would overflow `int`), or a token that is not a complete integer is
rejected at parse.

#### `-d INT` — X-dropoff

Off-diagonal X-dropoff for the Z-drop heuristic. Controls how far an alignment
extension continues after a score drop. Must be non-negative.

#### `-r FLOAT` — re-seeding factor

Seeds longer than `-k * FLOAT` are re-seeded internally to find sub-seeds (bwa-mem's
second seeding round). Lowering produces more seeds / higher sensitivity at greater
cost; raising (e.g. `-r 10`) suppresses the round. Round 2 is genuine
split-read/divergence sensitivity, so only suppress it on known-clean data — see
[Settings profiles → `-y 0`](../best-practices/settings-profiles.md#third-round-seeding--y-0).
`FLOAT` must be in `0..32768`, so that `-k` times `-r` fits an `int` for
every accepted `-k`; at the default `-k`, `-r 32768` already re-seeds only
seeds longer than 622 kbp.

#### `-y INT` — third-round seed occurrence threshold

bwa-mem's third seeding round: for each read position, grow an exact match until it
occurs fewer than `INT` times in the genome (default 20), then emit it as a seed — a
repeat-region safety net. **`-y 0` disables the round**, cutting ~11–30 % of alignment
CPU with F1-near-neutral accuracy; it is part of the recommended profile. For the
regime sweep and rationale, see
[Settings profiles → `-y 0`](../best-practices/settings-profiles.md#third-round-seeding--y-0).
`INT` must be in `0..2147483647`, because the round reads it as a 32-bit
value.

#### `--legacy-reader` — use the legacy input reader

Read input with the legacy `gzFile`/`kseq` reader instead of the default
content-detecting fast reader. An escape hatch for A/B baselining or working
around an input the fast reader mishandles; not needed in normal use.
On well-formed input both readers give the same records. Both reject one input
that plain kseq accepts: an `@` record cut before its `+` line, once the file has
given a record with a `+` line, is an error rather than a read with no quality
(see
[What's different → Malformed reads input](../whats-different/equivalence.md#malformed-reads-input)).

### How values are parsed

Every numeric value must be complete: a typo, trailing characters (`5x`), a
fraction or exponent where an integer is expected (`2.5`, `1e3`), a number
past the field's range, and `inf` or `nan` are refused with an `ERROR:` line
rather than read as a prefix or as 0. A leading `+` or space is allowed.
Integers are decimal (`0x10` is refused); a `FLOAT` is anything C's `strtod`
reads, hexadecimal floats included, as bwa's `atof` did. `-I` is the one
exception for fractions: it reads each of its fields as a number and rounds
the integer ones. `-O`, `-E`, `-L` and `-h` take `INT[,INT]`; like bwa, they
accept any punctuation character as the separator (`5;10` is `5,10`) except
`.`, so `2.5` is refused as a fraction rather than run as `2,5`. The ranges
are given with the options above; `-s`, `-G`, `-N` and `-Q`, which have no
section of their own, take an integer in `0..2147483647`, and `-X` a number in
`0..FLT_MAX` (about `3.4e38`). `--cohort-ramp-ratio` (and
`BWA_MEM3_COHORT_RAMP_RATIO`) only has to parse: a ratio that is not above 1,
`nan` included, is reported with an `[M::]` line and replaced by the default
ratio rather than refused.

## Notes / Gotchas

> **Warning — --meth requires a --meth index**
>
> Running `bwa-mem3 mem --meth` against a standard (non-c2t) index produces
> incorrect alignments without an error. Confirm that the index was built with
> `bwa-mem3 index --meth` before aligning bisulfite data.
>
> **Note — SIMD variant printed to stderr at startup**
>
> When mem starts it prints a banner (`Executing in AVX512 mode!!` etc.) to
> stderr. This is informational and does not affect stdout output.

---

**See also:**
[User Guide — Aligning short reads](../user-guide/aligning.md) ·
[Running in low memory](../low-memory.md) ·
[User Guide — Output: SAM/BAM, headers, tags](../user-guide/output.md) ·
[CLI Reference — index](index-cmd.md) ·
[Methylation Reference — Overview](../methylation/overview.md) ·
[Best Practices — Output format](../best-practices/output-format.md)
