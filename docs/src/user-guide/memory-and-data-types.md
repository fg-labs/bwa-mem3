# Memory budgeting and data-type tuning

Most short-read alignments run comfortably with default settings. A handful of
situations push memory hard enough to matter: tight memory caps (containers,
cgroups, schedulers), very high thread counts, and data types with unusually
wide insert-size distributions such as Hi-C. This page explains how peak memory
is built up, how to fit a run inside a fixed cap, and how to align Hi-C and
similar data without wasting memory.

## How peak memory is built up

Peak resident memory during `bwa-mem3 mem` is the sum of two parts:

```text
peak RSS  ≈  resident index  +  per-batch working set
```

**Resident index.** The FM-index, packed reference (`.pac`), and related
structures are loaded once and shared across all threads (there is no per-thread
copy). For hg38 the resident index baseline is roughly **9.9 GiB**. This is fixed
for a given reference and does not change with `-t` or `-K`. Each process also
holds a seed jump table, 358 MB on hg38 (smaller on smaller references;
`BWA3_BWTSEED_JUMP` sets its depth, see
[Performance → Seed jump table](../whats-different/performance.md#seed-jump-table-pr-672)):
its own, built at load, unless its index is attached from a `bwa-mem3 shm` segment
that holds the table (lever 4 below): then it reads that copy in place on huge
pages, or copies it into private memory on 4 KB pages.
The measurements below predate that table's depth-12 default on hg38.

The loader packs the SA samples' high parts, one byte each on disk, to one bit
in memory on hg38, so the resident index is smaller than the files on disk.
In same-host hg38 measurements with 1,000 read pairs at `-t 16`, built with
clang 19.1.7, packing reduced median peak RSS from **11.18 to 10.55 GiB** on
AMD EPYC 9R14 (Zen 4, x86_64, AVX-512BW) and from **11.06 to 10.41 GiB** on
AWS Graviton4 (aarch64, NEON), across six interleaved runs per build.
The first value in each pair is the unpacked high-part baseline. These process
peaks include load-time and alignment allocations, not just the resident index.

The *memory* figures on this page are binary (GiB) even where written "GB" — that is
the convention the old 15 GB figure used, and the aligner's own profiler reports
mebibytes. The `.0123` **file sizes** are the exception: those are decimal, so the
~6.4 GB quoted below is the same 5.99 GiB file, stated the way the rest of the
documentation states it.

`mem` reconstructs the reference bases it needs for scoring and extension
directly from the packed `.pac` on demand (*pac-fetch*), so the unpacked
`.0123` reference (~6.4 GB on hg38) is **neither loaded nor required on disk** —
the `.pac` already holds the same bases at one-quarter the size. This is the
only reference path and is byte-for-byte identical to the historical `.0123`
load. On hg38 (5M read pairs, `-t 16`) pac-fetch lowered peak RSS by **~6.2 GB**
for a plain alignment and **~6.3 GB** for `--meth`, at neutral-to-slightly-faster
wall time.

**Per-batch working set.** On top of the index, each in-flight batch holds the
reads, their seeds, candidate alignment regions, and the reference windows used
by mate rescue. This scales with the *effective batch size* (below) and with the
data: longer reference windows — for example wide mate-rescue windows — make it
larger.

### Methylation (`--meth`) mode

`--meth` loads a **dual index**: the doubled seed FM-index for seeding plus the
**original** reference's packed `.pac` for scoring/extension. The seed FM-index
is roughly twice the size of a plain FM-index (its contigs are doubled), so the
resident index for hg38 is on the order of **22 GB** (seed FM-index ~21 GB +
original `.pac` ~1 GB), versus ~9.9 GiB for a plain alignment. (The `--meth`
figure is an estimate from the index sizes; unlike the plain figure above it has
not been re-measured.)

As with plain alignment, the original reference's bases are pac-fetched from its
`.pac` — the original unpacked `.0123` (~6.4 GB) is **neither built nor loaded**.
The seed index's own unpacked `.0123` (~13 GB) and packed `.pac` (~1.6 GB) are
likewise **neither built nor loaded** — `mem --meth` extends against the original
reference, never the seed, so the seed's bases are never read. (Earlier `--meth`
builds loaded the original `.0123` plus both seed files, costing ~20 GB of extra
RSS in total.) Under `bwa-mem3 shm --meth` the staged seed segment is likewise
seed-only, omitting the seed PAC and `.0123`. The per-batch levers below (`-K`,
`-t`) apply unchanged.

## Effective batch size: `-K` and the `-t` multiplier

The single most important knob for per-batch memory is the effective batch size,
and it is easy to misjudge because of how it interacts with `-t`:

```text
no -K     effective batch = chunk_size × n_threads   (chunk_size default 10,000,000)
-K INT    effective batch = INT                       (fixed, regardless of n_threads)
```

So with the default `chunk_size` and `-t 16`, each batch is
`10,000,000 × 16 = 160,000,000` bases — **not** 10 M. Setting `-K 1000000` makes
the batch a fixed 1 M bases regardless of thread count: in that example a **160×**
reduction in the per-batch working set, not 10×.

Two consequences worth remembering:

- Raising `-t` raises peak memory by default, because the batch grows with the
  thread count. If you scale threads up on a memory-constrained host, scale `-K`
  down to compensate.
- `-K` also makes output deterministic across different `-t` values (see
  [`-K` in the mem reference](../cli/mem.md)), which is why it is useful for
  reproducibility independent of memory.

### What the multiplier costs, measured

hg38, 5M read pairs, `c8g.16xlarge`, warm page cache, peak RSS from the aligner's
own profiler. Batch size and thread count are varied independently, one run per
cell:

| effective batch | `-t 16` | `-t 64` |
|---|---:|---:|
| 160,000,000 bases | **14.45 GB** — default at `-t 16` | 16.94 GB — `-K 160000000` |
| 640,000,000 bases | 22.29 GB — `-K 640000000` | **24.27 GB** — default at `-t 64` |

Read it two ways:

- **Down a column: the batch is what costs memory.** Quadrupling it adds 7.8 GB at
  `-t 16` and 7.3 GB at `-t 64`.
- **Across a row: threads cost little once the batch is pinned.** 48 extra threads
  add 2.49 GB and 1.98 GB respectively — on the order of 40–50 MB per thread of
  per-thread scratch.

The bold cells are the defaults, and they sit on the diagonal. That is the whole
point: with no `-K`, raising `-t` moves you down *and* across at the same time, so
peak memory tracks the thread count even though only the batch term requires it.
Along that diagonal peak RSS is **14.45 / 18.44 / 24.27 GB at `-t 16 / 32 / 64`**.
Extrapolating the batch term (this part is arithmetic, not measurement) puts
`-t 128` near 37 GB and `-t 192` near 50 GB — enough to decide a machine type.

Pinning the batch is close to free: at `-t 64`, `-K 160000000` measured 23.88 s of
in-process alignment time against the default's 23.98 s, so the ~30 % memory
reduction cost no throughput. Those are single runs, so read the wall figures as
"no measurable cost" rather than as a speedup.

Two caveats before generalising. Every absolute value above includes the resident
hg38 index, so it is the *differences* between cells that transfer to another
reference, not the totals. And `-K` changes how reads are grouped into batches,
which changes each batch's `mem_pestat` insert-size estimate — so a run with `-K`
is not byte-identical to one without, even though it is stable across `-t`.

## Fitting a run inside a memory cap

Under a hard cap (a `--memory` cgroup limit, a Slurm `--mem`, a container limit),
budget like this:

```text
per-batch budget  ≈  memory cap  −  resident index  −  headroom
```

For hg38 under a 22 GB cap, that is roughly `22 − 9.9 − a couple ≈ 10 GiB` for
the per-batch working set. That is more headroom than this page used to claim,
because the index baseline was overstated — but note from the grid above that the
**default** batch at `-t 64` alone wants ~14 GB, so a 22 GB cap still needs `-K`.
The levers, in order of preference:

1. **Lower `-K`.** `-K 1000000` keeps the per-batch working set well under 1 GB
   for typical short reads and costs little throughput. This is the first thing
   to try.
2. **Lower `-t`.** Fewer threads shrink the default batch (since it is
   `chunk_size × n_threads`) and reduce concurrency-related overhead. Prefer
   adjusting `-K` first so you keep your cores busy.
3. **Shrink the index with `--low-memory`.** The resident index itself has a
   smaller form: [`mem --low-memory`](../cli/mem.md#--low-memory--the-smallest-memory-index-opt-in)
   holds the FM-index checkpoints in half the space and replaces the index's
   suffix-array samples with a smaller text-sampled set, after a one-time
   `bwa-mem3 tsa16 <idxbase>` (or `index --low-memory`). On hg38 the suffix-array
   samples take 1.8 GB instead of 3.3 GB, on top of the compact checkpoints' saving,
   for more CPU time than `--compact-occ`: a memory/runtime trade-off to measure on
   your workload and host. The design contract is byte-identical alignment
   records at the same suffix-array sampling (`@PG` `CL:` excepted); the retained
   correctness run covers macOS arm64 (NEON runtime) only, as the linked section's
   validation scope and limits say.
4. **Use `bwa-mem3 shm`** if you run several samples on one host: the index is
   mapped from a shared segment and its pages are shared across processes, so the
   ~9.9 GiB index is paid once rather than per process. The segment also holds
   the seed jump table (358 MB on hg38), which an attached process reads in
   place when the table's part of the segment is on huge pages (when any of it
   is on 4 KB pages each process copies it into private memory instead of
   building it). See
   [Quick start: shared-memory index](../getting-started/quick-shm.md).

> **Tip — a silent OOM looks like a truncated BAM**
>
> When the kernel OOM-kills `bwa-mem3` (for example, a process exceeding its
> cgroup limit), it receives `SIGKILL` with no error message. A downstream
> `samtools` in the same pipe may still exit 0, leaving a **header-only or
> truncated BAM that masquerades as success**. Always run alignment pipes under
> `set -o pipefail` and verify the output BAM is non-empty (e.g. a record count
> or `samtools quickcheck`) before treating a run as complete.

## Hi-C and other wide-insert data

Mate rescue searches a reference window whose width is derived from the observed
insert-size distribution (roughly the inter-quartile range of inferred insert
sizes, scaled out by several multiples). For standard paired-end libraries this
window is a few hundred bases. For **Hi-C** (and capture-C / 3C-style data) the
"insert size" between mates is not a library property at all — mates are ligation
contacts that can sit anywhere in the genome — so the inferred distribution is
enormously wide and the per-attempt rescue window balloons to tens of kilobases.
The result is both wasted compute and a large per-batch working set, which is a
common cause of OOM on Hi-C.

The fix is to align Hi-C the way Hi-C pipelines expect, with `--hic`
(equivalently, `-5SP`):

```bash
bwa-mem3 mem --hic -t 16 --bam ref.fa hic_R1.fq.gz hic_R2.fq.gz \
  | samtools sort -n -@ 2 -o hic.namesorted.bam -
```

- **`-S`** skips mate rescue — this removes the wide rescue windows entirely and
  is the bulk of the memory and time saving.
- **`-P`** skips pairing, which is meaningless for Hi-C contacts. On its own it
  is *not* enough: mate rescue runs before the pairing step, so `-P` without
  `-S` still pays the full rescue cost this section is about.
- **`-5`** marks the alignment with the smallest coordinate as primary for split
  reads, the convention expected by Hi-C tools (Juicer, Arima, pairtools, etc.).

`--hic`/`-5SP` is the standard Hi-C invocation for the `bwa mem` family; it is the
*correct* mode for Hi-C, not merely a memory workaround. Because it changes which
alignments are reported, apply it consistently across any runs you intend to
compare. Hi-C output is typically name-sorted (`samtools sort -n`) for the
downstream contact caller rather than coordinate-sorted.

For other data with genuinely large but real inserts (e.g. some long-fragment or
mate-pair libraries), mate rescue is still meaningful — keep it, but lower `-K`
to bound the per-batch working set rather than disabling rescue.

Where only the reads with the widest inferred ranges are the problem (the centromeric-satellite
pairs of [#810](https://github.com/fg-labs/bwa-mem3/issues/810), say, whose RF range is 34 kb),
[`--max-rescue-window`](../cli/mem.md#--max-rescue-window-int--skip-mate-rescue-over-long-windows-opt-in-not-byte-identical)
skips the rescues whose window is longer than a cap and runs the rest. It is opt-in and can
change output; if every window fits, output excluding `@PG` is unchanged.

> **Don't reach for `-I` here.** `-I` sets the FR distribution and skips
> inference for the rest, so on an RF library it disables mate rescue for
> exactly the orientation you care about. Bound the per-batch working set with
> `-K`, as above. See [`-I` in the mem reference](../cli/mem.md).

---

**See also:**
[Threading and resource use](threading.md) ·
[Aligning short reads (mem)](aligning.md) ·
[`mem` CLI reference](../cli/mem.md) ·
[Quick start: shared-memory index](../getting-started/quick-shm.md) ·
[Best Practices: anti-patterns](../best-practices/anti-patterns.md)
