# Running in low memory

Peak memory in `bwa-mem3 mem` is the loaded index plus one batch of reads. Find your run
in the table, then read its section.

| Your run | Do this |
|---|---|
| Any `mem` run on a human-scale genome | Add `--compact-occ`, and pin the batch with `-K 10000000` (measured at `-t 16`). Neither needs a new index file |
| Plain (not `--meth`), still too large | `bwa-mem3 tsa16 ref.fa` once, then `--low-memory` in place of `--compact-occ` |
| `--meth` on a human-scale genome, still too large | `bwa-mem3 re-sa -u 4 ref.fa.meth` once, and keep `--compact-occ`. `--low-memory` is refused here |
| Several samples on one Linux host | Stage one shared copy: `bwa-mem3 shm --compact-occ ref.fa`, with `--meth` for `--meth` runs |
| Building the index | Plain: `index -u 4` lowers the hg38 estimate from about 24 to 21 GiB, and `convert-index` needs far less if you have a `bwa` index. `--meth`: nothing lowers its 48 GiB. Or build on a larger host and copy the files |

Sizes on this page are GiB (2^30 bytes) or GB (10^9 bytes), as written. For how peak
memory is built up, see
[Memory model and data-type tuning](user-guide/memory-and-data-types.md).

## What each step saves and costs

Peak memory of whole runs on hg38 at `-t 16`, where the default batch is 160,000,000
bases.

| Setup | Plain | `--meth` |
|---|---:|---:|
| default | 14.5 GB | 27.8 GB |
| `--compact-occ` | 11.3 GB | 21.1 GB |
| `--low-memory` | 9.9 GB | refused |
| `re-sa -u 4`, `--compact-occ` | 10.0 GB | 17.7 GB |
| `--compact-occ -K 100000000` | 10.1 GB | |
| `--compact-occ -K 10000000` | 8.5 GB | 15.5 GB |
| `--low-memory -K 10000000` | 7.0 GB | refused |
| `re-sa -u 4`, `--compact-occ -K 100000000` | | 15.8 GB |
| `re-sa -u 4`, `--compact-occ -K 10000000` | | 12.1 GB |

Each figure is the median maximum resident set size of seven runs on an Apple M3 Ultra
(macOS, arm64, clang 21), with 5M read pairs: whole-genome reads for the plain runs,
EM-seq reads for `--meth`. An empty cell was not run. The alignment records were identical
across every setup with the same `-K`.

What it costs in time was measured earlier, as CPU time on Linux (hg38, 5M read pairs,
`-t 16`, clang 19.1.7) on Graviton4 (arm64, NEON), AMD Zen 4 and Intel Sapphire Rapids
(both x86-64, AVX-512BW). `--compact-occ` was within 0.3% of the default on the first two
and 3.8% slower on Sapphire Rapids; on chr21 it cost 3.9% to 6.7% and saved nothing
([PR #830](https://github.com/fg-labs/bwa-mem3/pull/830)). `--low-memory` cost another
3.4% to 5.9% over `--compact-occ`
([PR #846](https://github.com/fg-labs/bwa-mem3/pull/846)).

## Shrink the index and bound the batch

`--compact-occ` holds the index in less memory. The index files and the alignment records
do not change. Without `-K`, a batch holds 10,000,000 bases for each thread, so memory
grows with `-t`; `-K INT` fixes the batch at `INT` bases at any thread count.

```bash
bwa-mem3 mem --compact-occ -K 10000000 -t 16 ref.fa R1.fq.gz R2.fq.gz > out.sam
```

A run with `-K` is not byte-identical to a run without it or with another value: each
batch estimates the insert-size distribution from its own read pairs. The output is the
same at every `-t`. See [`-K`](cli/mem.md#-k-int--fixed-batch-size) and
[`mem --compact-occ`](cli/mem.md#--compact-occ--hold-the-occurrence-checkpoints-in-half-the-memory-opt-in).

## Plain runs: `--low-memory`, or a coarser sample rate

Two ways to go below `--compact-occ` measure the same. `--low-memory` leaves the index
alone and adds a file, `ref.fa.tsa16` (2.4 GB for hg38):

```bash
bwa-mem3 tsa16 -t 16 ref.fa          # or build with: bwa-mem3 index --low-memory ref.fa
bwa-mem3 mem --low-memory -t 16 ref.fa R1.fq.gz R2.fq.gz > out.sam
```

`re-sa -u 4 ref.fa` with `--compact-occ` adds no file but rewrites the index, as the next
section describes. bwa-mem2 then misreads that index, and under `--compat=bwa-mem2`
coordinates can depend on the sample rate: see
[Indexing the reference](user-guide/indexing.md#basic-indexing) and [`re-sa`](cli/re-sa.md).
A plain index of a very large genome, one where a base occurs 2^32 times or more, is
refused by `--low-memory` as a human `--meth` index is; use `re-sa` there. Building the
hg38 `.tsa16` at `-t 16` peaked at 8.4 GB (7.9 GiB) on an Apple M3 Ultra. Details:
[`mem --low-memory`](cli/mem.md#--low-memory--the-smallest-memory-index-opt-in),
[`tsa16`](cli/tsa16.md).

## Methylation runs on a human-scale genome

`mem --meth --low-memory` is refused for the `--meth` seed index of a human-scale genome:
A and T each occur 2^32 times or more in it, which that layout cannot count. Use
`--compact-occ` with a coarser suffix-array sample rate instead. `re-sa -u 4` keeps one
sample in 16 rows where the default keeps one in 8:

```bash
bwa-mem3 re-sa ref.fa.meth           # report the current rate (default: 1/8, shift 3)
bwa-mem3 re-sa -u 4 ref.fa.meth      # once: rewrite the seed index at 1/16
bwa-mem3 mem --meth --compact-occ -t 16 ref.fa R1.fq.gz R2.fq.gz > out.sam
```

- `re-sa` rewrites `ref.fa.meth.bwt.2bit.64` in place. To keep the faster index as well,
  copy the whole index and resample the copy: see [`re-sa`](cli/re-sa.md#common-usage).
- A copy staged in shared memory keeps its old rate. Run `bwa-mem3 shm -d`, then stage
  again. Staged indexes are found by file name, not directory, so while either copy is
  staged, a run on the other one attaches the staged copy.
- The alignment records do not depend on the sample rate here. The one mode where they
  can, `--compat=bwa-mem2`, is not accepted with `--meth`.

## Several samples on one host

On Linux, stage the index once in shared memory. Every `mem` on the host then maps the
same copy, so the index is paid for once, not once per process; each process still needs
its own batch memory. First mount `/dev/shm` with `huge=advise`: see
[the `shm` page](cli/shm.md#huge-pages-mount-devshm-with-hugeadvise-or-hugewithin_size).

```bash
bwa-mem3 shm --compact-occ -t 16 ref.fa      # --meth runs: shm --meth --compact-occ
bwa-mem3 mem -t 16 ref.fa s1_R1.fq.gz s1_R2.fq.gz > s1.sam
bwa-mem3 mem -t 16 ref.fa s2_R1.fq.gz s2_R2.fq.gz > s2.sam
bwa-mem3 shm -d                              # drops every staged index
```

`mem` attaches the staged index with no extra flag, in the layout it was staged with. A
plain index that has its `.tsa16` stages with `shm --low-memory` instead. Resample a
human-scale `--meth` index (above) before staging it. More:
[Quick start: shared-memory index](getting-started/quick-shm.md).

## Building the index

`bwa-mem3 index` estimates its peak before it starts and exits with code 3 if the
estimate is over its budget; it never builds more slowly to fit. `--max-memory` sets the
budget that is checked, not a cap on what the build uses.

- Plain: the hg38 estimate is about 24 GiB (plan a 26 GiB host). `index -u 4` lowers it to
  about 21 GiB (23 GiB) and writes the index that `re-sa -u 4` gives.
- Plain, with an index from the original `bwa`: [`convert-index`](cli/convert-index.md)
  writes the same index file from it. On hg19 at `-t 16` it peaked at 9.4 GB where
  `index` took 19.4 GB (Apple M3 Ultra, arm64, NEON).
- `--meth`: about 48 GiB (51 GiB host). It takes no `-u`, so nothing lowers it.
- `index --low-memory` does not lower the build's memory: it only also writes the `.tsa16`.

The index format is the same on every platform, so a larger host can build it, and run
`tsa16` or `re-sa`, once. More:
[Indexing: time and memory](user-guide/indexing.md#time-and-memory).

## Fitting a hard memory cap

Under a cgroup, container or scheduler limit:

```text
batch budget  =  memory cap  -  loaded index  -  headroom
```

A plain hg38 index loads at about 9.9 GiB, and the default batch at `-t 64` takes about
14 GiB, so a 22 GiB cap needs `-K` there. Both figures are from the
[memory model page](user-guide/memory-and-data-types.md#what-the-multiplier-costs-measured),
whose grid was measured on a `c8g.16xlarge` (arm64) before the seed jump table's present
default depth.

> **Tip: a silent out-of-memory kill looks like a truncated BAM**
>
> When the kernel kills `bwa-mem3` for exceeding its limit, there is no error message. A
> `samtools` later in the same pipe can still exit 0 and leave a header-only or truncated
> BAM, which `samtools quickcheck` accepts. Run alignment pipes under `set -o pipefail`,
> and compare the primary-record count (`samtools view -c -F 0x900`) with the number of
> reads.

---

**See also:**
[Memory model and data-type tuning](user-guide/memory-and-data-types.md) ·
[Threading and resource use](user-guide/threading.md) ·
[`mem` CLI reference](cli/mem.md) ·
[`re-sa`](cli/re-sa.md) · [`shm`](cli/shm.md)
