# Threading and resource use

## The `-t` flag

```text
-t INT   number of threads [1]
```

bwa-mem3 parallelizes alignment by dividing the input into fixed-size batches
(controlled by `-K`) and processing batches concurrently. Threads share the
in-memory FM-index; there is no per-thread copy.

`-t` accepts up to 256 threads; a value above 256 is clamped to 256 (with a
warning printed to stderr) rather than rejected, since the per-thread
profiling arrays are sized to that maximum.

`-t` sets the alignment threads, not every thread: with compressed BAM output
(`--bam=1..9`) and no `--bam-threads`, the BGZF deflate pool has at least 2
threads (levels 1–3) or 4 (levels 4–9) even below `-t 8`, so `--bam=6 -t 1`
runs 4 deflate threads beside the worker. Pass `--bam-threads N` to bound it
(for example on a scheduler slot of one core).

## How threads interact with performance

### Where threads help

- Seed finding (SMEM enumeration) is fully parallel across reads in a batch.
- Extension (banded Smith-Waterman) is fully parallel.
- Pair rescue is parallel.
- BAM encoding (when `--bam` is active) is parallel.

### Where threads stop helping

Thread count and wall-clock alignment time scale well to approximately 16–32
threads on a modern CPU. Beyond that, several effects conspire to flatten the
curve:

1. **FM-index bandwidth.** The resident index for hg38 is ~9.9 GiB and does not fit
   in the L3 cache of any current server. At high thread counts, threads contend
   for memory bandwidth accessing the BWT.
2. **IO contention.** On spinning disk or a shared network filesystem,
   concurrent reads of the same large index file saturate IO bandwidth before
   the CPU is saturated.
3. **Output serialization.** SAM output is serialized per-record to stdout.
   Compressed BAM (`--bam=1..9`) additionally deflates each BGZF block; that
   deflate is parallelized by `--bam-threads`, which defaults to `max(2, -t/8)`
   at `--bam=1..3` and `max(4, -t/4)` at `--bam=4..9` (integer division), so the
   pool follows the level and `-t` to keep compression hidden behind alignment.
   The measurements behind the default (a 5M-read hg38 WGS slice on Graviton4,
   NEON, and chr21 pairs at `-t 8` on Zen 4, AVX-512BW, and Graviton4, all clang
   19) are in [`--bam-threads`](../whats-different/features.md#--bam-threads-int--parallel-bgzf-compression);
   the gain depends on the workload and platform. Both `--bam` and `--bam=0` produce uncompressed BAM in a BGZF
   container (`--bam=0` is the default when `--bam` is given without a level), so
   there is no deflate to parallelize.

### Recommended thread counts

| Machine | Recommended `-t` | Notes |
|---------|-----------------|-------|
| 16-core workstation | 12–14 | Leave 2 cores for `samtools sort` |
| 32-core server | 24–28 | Leave cores for downstream and OS overhead |
| 64-core server | 40–48 | Marginal returns above 48; test with your workload |
| Multiple parallel runs | divide evenly | See below |

These are starting points. Profile with your specific data and storage
configuration to find the practical optimum.

## Running multiple parallel alignments

When running multiple `bwa-mem3 mem` processes on the same machine, divide
threads so that the total does not exceed the physical core count. For example,
on a 32-core machine running four concurrent samples:

```bash
# Four parallel runs, 8 threads each
for sample in a b c d; do
  bwa-mem3 mem --bam -t 8 ref.fa ${sample}_R1.fq.gz ${sample}_R2.fq.gz \
    | samtools sort -@ 2 -o ${sample}.bam - &
done
wait
```

Using shared memory (`bwa-mem3 shm`) amortizes the index read-in cost across
all four runs. See [Quick start: shared-memory index](../getting-started/quick-shm.md)
and [Best Practices: multi-sample workflows](../best-practices/multi-sample.md).

## One run on several nodes

To spread a single sample's alignment over several machines, build
`bwa-mem3.mpi` and launch it with MPI: each rank (usually one per node) aligns
some of the run's batches with its own `-t` threads, and for the same `-t`
and `-K` the output is the single-process output (`@PG` aside). Modes that
cannot match it are refused on more than one rank, for example `--fast` on two
read files without `-I` or `--insert-size-file`; see
[What is the same as a single process](mpi.md#what-is-the-same-as-a-single-process).
That has been checked on
a synthetic fixture with all ranks on one host, on Linux x86_64 (AVX2 tier) and
macOS arm64 (NEON tier); see [What is tested](mpi.md#what-is-tested). It is
experimental; see [Aligning one run on several nodes (MPI)](mpi.md).

## Memory use

> **`-t` changes the output, not just the speed.** The default batch size is
> `chunk_size × -t`, and each batch's `mem_pestat` insert-size estimate is drawn
> from the reads in that batch — so the same input aligned at different thread
> counts can differ on a small number of records. `bwa` and `bwa-mem2` behave
> identically here. Pass **`-K INT`** to pin the batch size and make output
> independent of `-t`; do this for regression tests, release gating, and any
> comparison against `bwa`/`bwa-mem2`. See [Aligning → `-K`](aligning.md).

Peak RAM is the resident index (~9.9 GiB for hg38, ~22 GiB under `--meth`) plus a
per-batch working set that scales with the *effective* batch size. The index term
is fixed with respect to `-t`; the per-batch term is **not**, because the default
effective batch is `chunk_size × n_threads`. Raising `-t` therefore raises peak
memory unless you pin the batch with `-K`.

Measured on hg38 with 5M read pairs, peak RSS is **14.45 / 18.44 / 24.27 GiB at
`-t 16 / 32 / 64`**, and pinning `-K 160000000` at `-t 64` brings that back to
16.94 GiB — about 30 % less memory at no measurable throughput cost. So if you
raise `-t` on a memory-constrained host, lower `-K` to compensate; and if you are
sizing a machine for high thread counts, size it for the batch, not the index.

The per-batch term is what tips memory-constrained or wide-window (e.g. Hi-C) runs
into OOM, and `bwa-mem3 shm` lets concurrent processes share one physical copy of
the index. For the full budgeting model, the measured `-K`/`-t` grid and the
caveats on those numbers, see
[Memory budgeting and data-type tuning](memory-and-data-types.md).

## IO recommendations

- **Use local NVMe storage** for the index files when possible. The ~11 GB index
  read is the dominant IO event at the start of each `mem` run.
- **Write BAM (`--bam`) to a fast local disk** or pipe directly to
  `samtools sort`. Avoid writing uncompressed SAM to a network filesystem.
- **Separate read and write paths** if your storage topology allows it:
  read the index from one volume and write sorted BAM to another.

---

**See also:**
[Aligning short reads (mem)](aligning.md) ·
[Memory budgeting and data-type tuning](memory-and-data-types.md) ·
[Memory allocator (mimalloc)](allocator.md) ·
[Quick start: shared-memory index](../getting-started/quick-shm.md) ·
[Best Practices: multi-sample workflows](../best-practices/multi-sample.md) ·
[Best Practices: optimization checklist](../best-practices/optimization-checklist.md)
