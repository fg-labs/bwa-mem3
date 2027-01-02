# bwa-mem3

[![CI](https://github.com/fg-labs/bwa-mem3/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/fg-labs/bwa-mem3/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/fg-labs/bwa-mem3/branch/main/graph/badge.svg)](https://codecov.io/gh/fg-labs/bwa-mem3)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/bwa-mem3.svg?label=bioconda)](https://anaconda.org/bioconda/bwa-mem3)
[![Documentation](https://img.shields.io/readthedocs/bwa-mem3?label=docs)](https://bwa-mem3.readthedocs.io)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/fg-labs/bwa-mem3/blob/main/LICENSE)

bwa-mem3 is a short-read aligner derived from [bwa-mem2](https://github.com/bwa-mem2/bwa-mem2),
carrying correctness fixes, performance improvements, and new features (methylation alignment,
shared-memory index, mimalloc allocator) maintained by [Fulcrum Genomics](https://fulcrumgenomics.com).

<!-- FG-PERF-CLAIM:start -->
On a human whole genome it is about 15x faster than `bwa` and 7x faster than `bwa-mem2` on x86, and about 12x faster than `bwa` on Arm, using an optional denser index ([Performance](#performance)).
<!-- FG-PERF-CLAIM:end -->

## Quick start

[Install](#install) bwa-mem3, index the reference once, then align and sort with [samtools](https://www.htslib.org):

```bash
bwa-mem3 index ref.fa
set -o pipefail  # report a failed alignment, not just a failed sort
bwa-mem3 mem --bam -t 16 ref.fa R1.fq.gz R2.fq.gz | samtools sort -@ 8 -o out.bam -
```

`--bam` writes uncompressed BAM, so `samtools sort` does not have to parse SAM text.

For bisulfite or EM-seq reads from directional libraries, build the index with `bwa-mem3 index --meth ref.fa` and add `--meth` to `mem`; see the [methylation quick start](https://bwa-mem3.readthedocs.io/en/latest/getting-started/quick-meth.html). Non-directional and PBAT libraries are not supported, and bwa-mem3 does not detect them.

## Before you switch

By default, bwa-mem3 gives bwa-mem2's alignments plus [correctness fixes](https://bwa-mem3.readthedocs.io/en/latest/whats-different/correctness.html), two extra tags (`MQ:i`, `HN:i`) and a longer header. With `--compat=bwa-mem2` or `--compat=bwa-mem`, alignment records are byte-identical to bwa-mem2 v2.2.1 or bwa 0.7.19 when both runs use the same `-t` and `-K`. The `@PG` header line still differs, and records can differ in [some cases](https://bwa-mem3.readthedocs.io/en/latest/whats-different/equivalence.html#compat-exceptions). This was measured on human data: 22.5M records against bwa-mem2 on x86 (AVX2), and 323M against bwa on x86 (AVX2, AVX-512) and Arm (NEON). [Equivalence](https://bwa-mem3.readthedocs.io/en/latest/whats-different/equivalence.html#byte-identical-output---compat) lists the datasets and hosts.

- **A bwa index must be converted or rebuilt.** Releases after 0.19.0 convert it with `bwa-mem3 convert-index ref.fa`; 0.19.0 and earlier do not have that command, so rebuild the index from the FASTA ([steps](https://bwa-mem3.readthedocs.io/en/latest/getting-started/migrating.html)). A bwa-mem2 index is reused as it is, except with `--meth`, which needs its own index.
- **`--fast` changes alignments.** It is not record-identical to the default, and most of the reads it places differently have `MAPQ` 0. Read [Three ways to run it](#three-ways-to-run-it--plain---compat---fast) before using it in a production pipeline.
- **`bwa-mem3 shm` needs huge pages on Linux.** Mount `/dev/shm` with `huge=advise` before staging the index, or alignment uses more CPU than with an index loaded from disk (hg38, 5M read pairs, `-t 16`: +33% on Zen 4 x86-64 AVX-512BW, +26% on Graviton4 arm64 NEON; [commands and measurements](https://bwa-mem3.readthedocs.io/en/latest/cli/shm.html#huge-pages-mount-devshm-with-hugeadvise-or-hugewithin_size)).

## Performance

<!-- FG-PERF-HEADLINE:start -->
**bwa-mem3 is about 15x faster than `bwa` and 7x faster than `bwa-mem2` on x86, and about 12x faster than `bwa` on Arm.** `--fast` is faster still, but [changes some alignments](#three-ways-to-run-it--plain---compat---fast).

Measured with v0.19.0 on 5M human whole-genome read pairs (`wgs-5M`) at 16 threads, against `bwa` 0.7.19 and `bwa-mem2` v2.2.1:

| host | wall time (s) | vs `bwa` | vs `bwa-mem2` | vs `minibwa` |
|---|---:|---:|---:|---:|
| x86: AMD (m8a, AVX-512) | 13.58 / 8.52 | 14.78x / 23.56x | 7.03x / 11.20x | 2.34x / 3.73x |
| Arm: Graviton4 (m8g, NEON) | 21.51 / 11.73 | 11.73x / 21.50x | — | 1.89x / 3.46x |
<!-- FG-PERF-HEADLINE:end -->

Each cell is default mode / `--fast`. A ratio is the other aligner's wall time divided by bwa-mem3's on the same host, so above 1 means bwa-mem3 is faster. `minibwa` is commit [`d6d9f87d`](https://github.com/lh3/minibwa), and `bwa-mem2` has no Arm build.

**These bwa-mem3 times use a denser suffix-array index than the default one.** Build it with `bwa-mem3 re-sa -u 1` (v0.13.0 and later). For hg38 it adds about 12 GB on disk and 10 GB of memory ([`re-sa`](https://bwa-mem3.readthedocs.io/en/latest/cli/re-sa.html#performance)). In default mode it changes no alignment records; under `--compat=bwa-mem2` it can change coordinates. The other aligners use their own default indexes. [Benchmarks](https://bwa-mem3.readthedocs.io/en/latest/performance/benchmarks.html#same-host-speed-tables) has the method and the identity check.

### Speed by release

<!-- FG-PERF-TREND:start -->
Each time a release ships, every earlier release and the other aligners (`bwa-mem2` on x86 only) are timed again on the same two hosts. Over the 9 releases timed on the denser index, v0.13.0 to v0.19.0, default-mode wall time went from 29.79 s to 13.58 s on x86 (2.19x faster) and from 54.58 s to 21.51 s on Arm (2.54x faster).
<!-- FG-PERF-TREND:end -->

<details>
<summary><b>Wall time of every release since v0.2.1, with bwa, bwa-mem2 and minibwa, on both hosts</b></summary>

<br>

- Each cell is default mode / `--fast`; releases before v0.5.0 have no `--fast` time. All times are for `wgs-5M` with 16 threads.
- A `vs` ratio is that aligner's wall time divided by the row's, so above 1 means the row is faster. `vs previous release` is the same ratio against the row below: 1.332x is faster than the release before, and 0.978x took about 2% longer. v0.2.1's is against `bwa-mem2`, its predecessor.
- Rows marked `*` use the denser index described above; the other rows use the default index. The `vs previous release` marked † therefore includes the change of index. Releases before v0.15.1 are built without link-time optimization.
- Each time is the median of 5 rounds for rows marked `*` and of 2 rounds for the others. Every row is measured again at each release, so compare rows within a table, not with an older copy of it.

**x86: AMD (m8a, x86-64/AVX-512)**

<!-- FG-PERF-HISTORY-M8A:start -->
| release | wall time (s) | vs `bwa` | vs `bwa-mem2` | vs `minibwa` | vs previous release |
|---|---:|---:|---:|---:|---:|
| **v0.19.0**\* | **13.58 / 8.52** | **14.78x / 23.56x** | **7.03x / 11.20x** | **2.34x / 3.73x** | **1.158x / 1.075x** |
| v0.18.0\* | 15.73 / 9.16 | 12.76x / 21.92x | 6.07x / 10.42x | 2.02x / 3.47x | 0.994x / 1.010x |
| v0.17.0\* | 15.63 / 9.25 | 12.84x / 21.70x | 6.11x / 10.32x | 2.03x / 3.43x | 1.061x / 1.011x |
| v0.16.0\* | 16.59 / 9.35 | 12.10x / 21.47x | 5.75x / 10.21x | 1.91x / 3.40x | 1.124x / 1.133x |
| v0.15.1\* | 18.64 / 10.59 | 10.77x / 18.96x | 5.12x / 9.01x | 1.70x / 3.00x | 1.112x / 1.059x |
| v0.15.0\* | 20.72 / 11.21 | 9.69x / 17.91x | 4.61x / 8.51x | 1.53x / 2.83x | 1.063x / 1.082x |
| v0.14.1\* | 22.03 / 12.13 | 9.11x / 16.55x | 4.33x / 7.87x | 1.44x / 2.62x | 1.077x / 1.026x |
| v0.14.0\* | 23.73 / 12.45 | 8.46x / 16.12x | 4.02x / 7.67x | 1.34x / 2.55x | 1.255x / 1.085x |
| v0.13.0\* | 29.79 / 13.51 | 6.74x / 14.86x | 3.20x / 7.06x | 1.07x / 2.35x | 1.100x / 1.044x † |
| v0.12.0 | 32.76 / 14.10 | 6.13x / 14.24x | 2.91x / 6.77x | 0.97x / 2.25x | 1.299x / 1.255x |
| v0.11.0 | 42.57 / 17.69 | 4.72x / 11.35x | 2.24x / 5.40x | 0.75x / 1.79x | 1.065x / 1.062x |
| v0.10.0 | 45.34 / 18.78 | 4.43x / 10.69x | 2.10x / 5.08x | 0.70x / 1.69x | 0.983x / 1.004x |
| v0.9.0 | 44.56 / 18.86 | 4.51x / 10.64x | 2.14x / 5.06x | 0.71x / 1.68x | 0.996x / 0.986x |
| v0.8.0 | 44.37 / 18.59 | 4.52x / 10.80x | 2.15x / 5.13x | 0.72x / 1.71x | 1.137x / 1.211x |
| v0.7.0 | 50.46 / 22.52 | 3.98x / 8.91x | 1.89x / 4.24x | 0.63x / 1.41x | 1.002x / 0.988x |
| v0.6.0 | 50.58 / 22.25 | 3.97x / 9.02x | 1.89x / 4.29x | 0.63x / 1.43x | 1.075x / 1.058x |
| v0.5.0 | 54.37 / 23.55 | 3.69x / 8.52x | 1.76x / 4.05x | 0.58x / 1.35x | 0.951x |
| v0.4.0 | 51.72 | 3.88x | 1.85x | 0.61x | 0.981x |
| v0.3.0 | 50.74 | 3.96x | 1.88x | 0.63x | 1.080x |
| v0.2.2 | 54.78 | 3.66x | 1.74x | 0.58x | 1.035x |
| v0.2.1 | 56.71 | 3.54x | 1.68x | 0.56x | 1.683x |
| `bwa` | 200.75 | 1.00x | 0.48x | 0.16x | — |
| `bwa-mem2` | 95.44 | 2.10x | 1.00x | 0.33x | — |
| `minibwa` | 31.75 | 6.32x | 3.01x | 1.00x | — |
<!-- FG-PERF-HISTORY-M8A:end -->

**Arm: Graviton4 (m8g, arm64/NEON)**

<!-- FG-PERF-HISTORY-M8G:start -->
| release | wall time (s) | vs `bwa` | vs `bwa-mem2` | vs `minibwa` | vs previous release |
|---|---:|---:|---:|---:|---:|
| **v0.19.0**\* | **21.51 / 11.73** | **11.73x / 21.50x** | **—** | **1.89x / 3.46x** | **1.332x / 1.078x** |
| v0.18.0\* | 28.65 / 12.64 | 8.80x / 19.96x | — | 1.42x / 3.21x | 0.996x / 0.997x |
| v0.17.0\* | 28.53 / 12.60 | 8.84x / 20.02x | — | 1.42x / 3.22x | 1.015x / 1.013x |
| v0.16.0\* | 28.95 / 12.76 | 8.71x / 19.77x | — | 1.40x / 3.18x | 1.087x / 1.122x |
| v0.15.1\* | 31.48 / 14.32 | 8.01x / 17.62x | — | 1.29x / 2.84x | 1.097x / 1.089x |
| v0.15.0\* | 34.52 / 15.60 | 7.31x / 16.17x | — | 1.18x / 2.60x | 1.019x / 1.033x |
| v0.14.1\* | 35.19 / 16.11 | 7.17x / 15.66x | — | 1.15x / 2.52x | 1.183x / 1.076x |
| v0.14.0\* | 41.63 / 17.34 | 6.06x / 14.55x | — | 0.98x / 2.34x | 1.311x / 1.055x |
| v0.13.0\* | 54.58 / 18.29 | 4.62x / 13.79x | — | 0.74x / 2.22x | 1.076x / 1.021x † |
| v0.12.0 | 58.75 / 18.67 | 4.29x / 13.51x | — | 0.69x / 2.18x | 1.085x / 1.384x |
| v0.11.0 | 63.74 / 25.84 | 3.96x / 9.76x | — | 0.64x / 1.57x | 1.116x / 1.057x |
| v0.10.0 | 71.12 / 27.30 | 3.55x / 9.24x | — | 0.57x / 1.49x | 1.072x / 1.018x |
| v0.9.0 | 76.27 / 27.78 | 3.31x / 9.08x | — | 0.53x / 1.46x | 0.998x / 0.991x |
| v0.8.0 | 76.14 / 27.53 | 3.31x / 9.16x | — | 0.53x / 1.48x | 1.212x / 1.426x |
| v0.7.0 | 92.26 / 39.26 | 2.73x / 6.43x | — | 0.44x / 1.03x | 1.053x / 0.916x |
| v0.6.0 | 97.17 / 35.98 | 2.60x / 7.01x | — | 0.42x / 1.13x | 1.074x / 1.022x |
| v0.5.0 | 104.33 / 36.76 | 2.42x / 6.86x | — | 0.39x / 1.10x | 1.007x |
| v0.4.0 | 105.09 | 2.40x | — | 0.39x | 0.978x |
| v0.3.0 | 102.83 | 2.45x | — | 0.39x | 1.149x |
| v0.2.2 | 118.14 | 2.14x | — | 0.34x | 1.021x |
| v0.2.1 | 120.59 | 2.09x | — | 0.34x | — |
| `bwa` | 252.25 | 1.00x | — | 0.16x | — |
| `bwa-mem2` | — | — | — | — | — |
| `minibwa` | 40.61 | 6.21x | — | 1.00x | — |
<!-- FG-PERF-HISTORY-M8G:end -->

Hosts, version pins and how each run is timed: [Benchmarks](https://bwa-mem3.readthedocs.io/en/latest/performance/benchmarks.html#same-host-speed-tables).

</details>

## Three ways to run it — plain, `--compat`, `--fast`

bwa-mem3 has three alignment modes that differ in *what alignments come out*, not just in speed:

| mode | what comes out | when to use |
|---|---|---|
| **plain** (default) | bwa-mem2's alignments plus correctness fixes, two extra tags (`MQ:i`, `HN:i`) and a longer header | Migrating a pipeline, validating against bwa or bwa-mem2, or any new pipeline |
| **`--compat=bwa-mem2`**, **`--compat=bwa-mem`** | Alignment records byte-identical to bwa-mem2 v2.2.1 or bwa 0.7.19, with the same `-t` and `-K` | A clean diff against an existing bwa or bwa-mem2 golden |
| **`--fast`** | Faster; not record-identical to the default, and most reads it places differently have `MAPQ` 0 | High-throughput pipelines where you care about the confident, uniquely mapped calls |

With `--compat`, the `@PG` header line still differs, and records can differ in [some cases](https://bwa-mem3.readthedocs.io/en/latest/whats-different/equivalence.html#compat-exceptions). The two targets are not interchangeable: pick the aligner you compare against.

**What the default changes.** On the datasets re-measured for release 0.7.1 (`wgs-5M`, `wes-5M` and `hic-1M`, x86 `c6a`, AVX2), every alignment record is byte-identical to bwa-mem2 v2.2.1 once the two extra tags are removed; only those tags and the header differ. A cross-check found the Arm `c8g` (NEON) build's records identical to the `c6a` build's. Separately, no primary alignment differs on a 1.07M-record HG00096 WGS slice; that check covered x86 and primary alignments only.

**What `--fast` changes.** About 85% of the reads it places differently had `MAPQ` 0 in the default run (`wgs-5M` and `panel-twist-5M`). Of the reads with `MAPQ` 60, 0.011% moved on `wgs-5M` and at most 0.45% on `panel-twist-5M`. On simulated WGS and methylation reads, the share placed correctly changed by at most 0.02 percentage points. These figures come from the [release validation](https://bwa-mem3.readthedocs.io/en/latest/performance/benchmarks.html) datasets (`wgs-5M`, `wes-5M` and `panel-twist-5M` at 5M read pairs, `hic-1M` at 1M read pairs, `sbx-1M` at 1M single-end reads) on `.4xlarge` hosts of every SIMD tier (AVX2 `c6a`, AVX-512 `c7a`/`c7i`, NEON `c7g`/`c8g`; methylation on `m7i`), at `-t 16` and `-K 160000000`. They were measured with an earlier `--fast` that also banded mate rescue (`--rescue-kmer=6`); dropping the band [moved its records toward the default's](https://bwa-mem3.readthedocs.io/en/latest/cli/mem.html#--fast--speed-preset-opt-in-not-byte-identical).

`--compat` is mutually exclusive with `--fast` (and with `--meth` and `--proper-pair-from-emitted`). See [Alignment modes](https://bwa-mem3.readthedocs.io/en/latest/whats-different/modes.html) for the full side-by-side and [Equivalence with bwa-mem2](https://bwa-mem3.readthedocs.io/en/latest/whats-different/equivalence.html) for the field-by-field audit.

By default bwa-mem3 keeps bwa-mem2's command-line defaults, so it drops into an existing pipeline unchanged. For the fastest configuration — and what each recommended deviation from the bwa defaults trades for speed — see [Settings profiles: bwa drop-in vs recommended](https://bwa-mem3.readthedocs.io/en/latest/best-practices/settings-profiles.html).

**Full documentation:** <https://bwa-mem3.readthedocs.io>

## Install

The recommended way to install bwa-mem3 is via [bioconda](https://bioconda.github.io):

```sh
conda install -c bioconda -c conda-forge bwa-mem3 samtools
bwa-mem3 version
```

Prebuilt packages are available for `linux-64`, `linux-aarch64`, `osx-64`, and `osx-arm64`.

### Build from source

```sh
git clone --recursive https://github.com/fg-labs/bwa-mem3.git
cd bwa-mem3
make
./bwa-mem3 version
```

See the [installation guide](https://bwa-mem3.readthedocs.io/en/latest/getting-started/installation.html) for prerequisites and architecture-specific notes.

## Quick links

- [Benchmarks](https://bwa-mem3.readthedocs.io/en/latest/performance/benchmarks.html) — published results for every release, and how they are measured
- [Shared-memory index](https://bwa-mem3.readthedocs.io/en/latest/cli/shm.html) — `bwa-mem3 shm`, which stages the index once for many runs
- [bwa-mem3-rs](https://github.com/fg-labs/bwa-mem3-rs) — Rust bindings for bwa-mem3
- [bioconda recipe](https://github.com/bioconda/bioconda-recipes/tree/master/recipes/bwa-mem3) — conda package on bioconda
- [fgumi](https://github.com/fulcrumgenomics/fgumi) — UMI-aware consensus and deduplication
- [bwa-mem2](https://github.com/bwa-mem2/bwa-mem2) — upstream project

## License

MIT. See the [License page](https://bwa-mem3.readthedocs.io/en/latest/reference/license.html) in the docs.

## Citation

Please cite the bwa-mem2 paper (Vasimuddin Md et al., IPDPS 2019). See the [Citation page](https://bwa-mem3.readthedocs.io/en/latest/reference/citation.html) for BibTeX.

## Issues / contributing

File [issues](https://github.com/fg-labs/bwa-mem3/issues) and [pull requests](https://github.com/fg-labs/bwa-mem3/pulls) on [fg-labs/bwa-mem3](https://github.com/fg-labs/bwa-mem3).
