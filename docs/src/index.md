<h1 class="bm3-title"><span class="bm3-base">bwa-mem</span><span class="bm3-num">3</span></h1>

**A faster drop-in replacement for `bwa mem` and `bwa-mem2`, with correctness fixes.**

If you align short reads with bwa or bwa-mem2 today, your `mem` command line
works unchanged. By default, bwa-mem3 gives bwa-mem2's alignments plus
[correctness fixes](whats-different/correctness.md), two extra tags (`MQ:i`,
`HN:i`) and a longer header. With `--compat=bwa-mem2` or `--compat=bwa-mem`,
alignment records are byte-identical to bwa-mem2 v2.2.1 or bwa 0.7.19 when both
runs use the same `-t` and `-K`. The `@PG` header line still differs, and
records can differ in [some cases](whats-different/equivalence.md#compat-exceptions).
This was measured on human data: 22.5M records against bwa-mem2 on x86 (AVX2),
and 323M against bwa on x86 (AVX2, AVX-512) and Arm (NEON).
[Equivalence](whats-different/equivalence.md#byte-identical-output---compat) lists
the datasets and hosts.

## Why bwa-mem3

- **Drop in, go faster.** Same algorithm and same flags as bwa-mem2. On 5M
  whole-genome read pairs at 16 threads on x86 (AWS m8a, AVX-512), v0.19.0 is
  7.0x faster than bwa-mem2 v2.2.1 and 14.8x faster than bwa 0.7.19, or 11.2x
  and 23.6x with `--fast`, which changes some alignments. bwa-mem3 was timed on a
  [denser suffix-array index](cli/re-sa.md), which adds about 12 GB on disk and
  10 GB of memory for hg38, and the others on their default indexes. See [Benchmarks](performance/benchmarks.md).
- **Methylation in one binary.** A `--meth` flag adds native bisulfite/EM-seq
  alignment: variant-aware scoring by default (`--meth-scoring genomic`, or
  `neutral` — the TAPS default — which tolerates a conversion without rewarding
  it), or bwameth-compatible read *placement* (`--meth-scoring collapsed`). No Python, no inline conversion script, no separate
  post-processing step. One `bwa-mem3 index --meth ref.fa`, one
  `bwa-mem3 mem --meth ref.fa R1.fq R2.fq`, done — original-reference headers
  and Bismark tags emitted.
- **Stage the index once, align many.** A `bwa-mem3 shm` subcommand
  pins the FM-index in shared memory so back-to-back runs on the same host
  skip the ~11 GB index read every time.
- **Correctness fixes upstream haven't merged yet.** Tabs in `-R`,
  151+ bp reads, AVX-512 mate-rescue, kswv `score2` plateau across
  NEON/AVX2/AVX-512BW, mem_sam_pe proper-pair flag — every fix tracked
  back to the upstream PR or issue that found it.
- **Architecture-aware out of the box.** SSE4.1, SSE4.2, AVX, AVX2,
  AVX-512BW, and ARM64/NEON. One binary per platform; the dispatcher
  picks the right tier for your CPU in process at startup.

## Get started in 30 seconds

```bash
conda install -c bioconda -c conda-forge bwa-mem3 samtools
bwa-mem3 index ref.fa
set -o pipefail  # report a failed alignment, not just a failed sort
bwa-mem3 mem -t 16 ref.fa R1.fq.gz R2.fq.gz \
  | samtools sort -@ 8 -o out.bam
```

> **Tip — Emit BAM directly**
>
> For production pipelines, add `--bam=0` to skip the SAM text round-trip
> entirely. See [Best Practices: Output format](best-practices/output-format.md).

## Where to start

- **[Installation](getting-started/installation.md)** — Install from
  Bioconda, or build from source.
- **[Quick start: align paired-end FASTQs](getting-started/quick-align.md)**
  — Two commands to your first alignment.
- **[Quick start: methylation](getting-started/quick-meth.md)** — The
  one-binary `bwameth.py` replacement, in two commands.
- **[Best Practices](best-practices/build.md)** — Build, output
  format and deployment settings for production runs.
- **[Running in low memory](low-memory.md)** — What to set when a run or an
  index build must fit a memory limit.
- **[What's different from bwa-mem2](whats-different/overview.md)** —
  Every fix and feature, with upstream cross-references.

## What's in this book

- **[Getting Started](getting-started/installation.md)** — Install and run
  your first alignment.
- **[User Guide](user-guide/indexing.md)** — Indexing, alignment, output,
  threading, allocator notes.
- **[Performance](performance/overview.md)** — Where the speed comes from
  and how to get more.
- **[Best Practices](best-practices/build.md)** — Build, run, and deploy
  recommendations.
- **[CLI Reference](cli/overview.md)** — Every flag, auto-captured from
  `--help`.
- **[Methylation Reference](methylation/overview.md)** — `--meth` mode in
  full.
- **[What's Different from bwa-mem2](whats-different/overview.md)** — The
  full changelog, by category.
- **[Developer Guide](developer-guide/building.md)** — Build matrix, SIMD
  dispatch, regression tests, contributing.
- **[Related Projects](related-projects/bwa-mem3-rs.md)** —
  bwa-mem3-rs, fgumi, bwa-mem2 upstream, bwameth.py.
- **[Reference](reference/pr-catalog.md)** — fork-vs-upstream disposition, glossary,
  citation, license, changelog.

---

bwa-mem3 is a derivative of [bwa-mem2](https://github.com/bwa-mem2/bwa-mem2)
maintained by [Fulcrum Genomics](https://www.fulcrumgenomics.com). MIT
licensed. See [License](reference/license.md) and
[Citation](reference/citation.md).
