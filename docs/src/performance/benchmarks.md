# Benchmarks

Every performance and equivalence figure in this documentation comes from
[bwa-mem3-bench](https://github.com/fg-labs/bwa-mem3-bench), a public benchmarking suite that runs bwa-mem3 alongside
bwa, bwa-mem2 v2.2.1, minibwa and bwameth on AWS instances across the x86 AVX2,
x86 AVX-512 and Arm NEON SIMD tiers. Each release candidate is run through its
full matrix before being blessed. Other pages cite this one instead of linking
to the suite directly.

## Published results

- **[Results for each release](https://github.com/fg-labs/bwa-mem3-bench/blob/main/results/README.md)**: the
  latest release's same-host speed against bwa, bwa-mem2 and minibwa, then per
  release:
  - speed, memory and CPU efficiency on each dataset across six instance types;
  - agreement with bwa-mem2 (and bwameth for methylation), with the previous
    release, between Arm and x86, and between `--fast` and the default preset;
  - accuracy against simulated reads with known origins;
  - thread scaling from 1 to 64 threads.
- **[Methodology](https://github.com/fg-labs/bwa-mem3-bench/blob/main/results/methodology.md)**: how the numbers are
  produced, which host each measurement ran on, and which tags each agreement
  check ignores.

## Same-host speed tables

The [headline table](https://github.com/fg-labs/bwa-mem3#performance) and the [Speed by release](https://github.com/fg-labs/bwa-mem3#speed-by-release) tables in the README come from one run per host, in which the new release, every earlier bwa-mem3 release, `bwa`, `bwa-mem2` and `minibwa` align `wgs-5M`. The tables are regenerated at each release.

### Hosts and versions

- Version pins: `bwa` 0.7.19, `bwa-mem2` v2.2.1, `minibwa` commit [`d6d9f87d`](https://github.com/lh3/minibwa) (`minibwa-0.7`).
- "Arm" is Graviton4 m8g (arm64/NEON, no SMT). "x86" is AMD m8a (x86-64/AVX-512, no SMT).
- No Arm build of `bwa-mem2` exists, so its cells are blank on Arm.
- Both hosts are the general-purpose siblings of the c8g and c8a hosts used through v0.12.0: same CPU family, same core count, no SMT, but 4 GiB per vCPU instead of 2, so that every historical build fits in memory. Absolute times are therefore not comparable with versions of the table from before that change, only ratios within one table.
- The x86 host replaced an earlier Intel c7i one, which ran 16 vCPUs over 8 physical cores under 2-way SMT and so was not a core-for-core match for Graviton's 16 real cores.

### How each run is timed

- Every aligner and release for a given architecture runs interleaved on one fixed on-demand host, so these are same-host comparisons, not medians pooled across separate runs. The value shown is the median wall-clock time: of 5 rounds for v0.13.0 and later, and of 2 rounds for earlier releases and the three other aligners.
- `vs previous release` is the speedup over the previous release on the same host (`previous wall / this wall`, above 1 is faster), for the default mode and for `--fast`. The first release's predecessor is upstream `bwa-mem2`, which bwa-mem3 succeeds, so v0.2.1's value is its speedup over `bwa-mem2` (blank on Arm, where upstream has no build).
- `—` means the release predates the comparator or predates `--fast`.
- Since v0.16.0, every bwa-mem3 release in the tables, old ones included, writes BAM natively (`--bam=0`), while `bwa`, `bwa-mem2` and `minibwa` pipe SAM through `samtools view -u`. Earlier versions of the tables sent every aligner through SAM, so `vs previous release` stayed like-for-like but the comparator ratios are not comparable across that change.
- Since v0.17.0, every bwa-mem3 release whose Makefile supports link-time optimization (LTO), v0.15.1 onward, is built with it, old ones included. Releases before v0.15.1 predate it and are built without.
- Every row is measured again at each release, so neither absolute times nor ratios are comparable with earlier versions of the tables.

### The denser suffix-array index

bwa-mem3 v0.13.0 and later are timed with a denser suffix-array index: stride 2 instead of the default stride 8, built with [`bwa-mem3 re-sa -u 1`](../cli/re-sa.md) or staged with [`bwa-mem3 shm -u 1`](../cli/shm.md#-u-int--densify-the-staged-sa-sample-table), both new in v0.13.0. These are the rows marked `*`. Every older release and every other aligner uses the default index. All the starred releases share the index, so the `vs previous release` of each one after v0.13.0 is a like-for-like comparison; v0.13.0's own value also includes the change of index.

The denser index adds about 12 GB on disk and 10 GB of resident memory for hg38 ([measurements](../cli/re-sa.md#performance)).

In the default mode, the one timed here, alignment records are byte-identical on either index by construction, because each added suffix-array sample is computed from the on-disk ones. Only the `@PG` header line differs, since its command line names the index path. This was also measured:

- A full-content `fgumi compare bams` of `wgs-5M` (10,030,558 records) aligned on the stride-2 index against the stride-8 index, v0.13.0 against the output-identical v0.12.0, found 0 differences on both benchmark hosts, Graviton4 m8g (NEON) and AMD m8a (AVX-512).
- The change that added the index ([#510](https://github.com/fg-labs/bwa-mem3/pull/510)) found 0 differences in a record-by-record comparison of core SAM fields and tags on 5M-pair hg38 WGS and WES slices. That PR does not record the host or SIMD tier.

Under `--compat=bwa-mem2` this does not hold: a denser table can stop a suffix-array walk at a sampled row instead of the sentinel and so change coordinates (see [`--compact-occ`](../cli/mem.md#--compact-occ--hold-the-occurrence-checkpoints-in-half-the-memory-opt-in)).

## Datasets

| dataset | description |
| --- | --- |
| `wgs-5M` | Whole genome, 1000 Genomes HG00096, 5M read pairs |
| `wes-5M` | Whole exome, 1000 Genomes HG00100, 5M read pairs |
| `panel-agilent-qxt-5M` | Agilent SureSelect QXT hereditary-cancer panel, 5M read pairs (earlier releases used a Twist panel, `panel-twist-5M`) |
| `hic-1M` | HG002 Hi-C, 1M read pairs |
| `sbx-1M` | HG002 Roche SBX, ~1M single-end reads |
| `meth-twist-emseq-5M` | Twist EM-seq methylation, 5M read pairs |
| `sim-wgs-*`, `sim-meth-*` | Reads simulated from GRCh38 with known origins, for accuracy |

All are aligned to GRCh38 (the hg38 analysis set with decoys and ALTs) with
16 threads. Where to obtain each input is documented in the suite's
[data-setup guide](https://github.com/fg-labs/bwa-mem3-bench/blob/main/docs/data-setup.md).

## Release validation

Each release candidate runs the full matrix and must pass three gates before it
is blessed as the new reference ("golden") for the next release:

1. **vs the baseline aligner**: drift stays within each dataset's budget in the
   [expected-divergence registry](https://github.com/fg-labs/bwa-mem3-bench/blob/main/docs/expected-divergences.yaml)
   (see [Equivalence with bwa-mem2](../whats-different/equivalence.md)). DNA
   datasets are scored on concordance against bwa-mem2 v2.2.1; methylation
   datasets on confident relocation against bwameth (the share of primaries
   either aligner maps at MAPQ ≥ 20 that the two place at a different locus).
2. **vs the previous release**: at least 99.999% concordance on every cell that
   has a previous-release result. An intended alignment change is recorded in
   the release's entry in the
   [release ledger](https://github.com/fg-labs/bwa-mem3-bench/blob/main/docs/release-allowances.yaml),
   which is required to promote the release; the entry does not relax this
   check.
3. **Thread scaling**: pipeline efficiency does not regress.

The suite's [release runbook](https://github.com/fg-labs/bwa-mem3-bench/blob/main/docs/RELEASE.md) is the full
procedure; the [release process](../developer-guide/release.md) page covers the
bwa-mem3 side.

## Earlier one-off measurements

- The ALT-aware `--compat` byte-identity figures on
  [Equivalence with bwa-mem2](../whats-different/equivalence.md) have their
  per-cell breakdown in [bwa-mem3-bench#47](https://github.com/fg-labs/bwa-mem3-bench/pull/47).

## Per-release concordance history

Per-(release, sample) primary-alignment concordance against upstream bwa-mem2 v2.2.1 (bwameth.py for the methylation samples), with supplementary-alignment counts, for the bwa-mem3 releases shown below. Concordance is the minimum vs-baseline value over reps and x86 architectures (deterministic per sample); `supp_query`/`supp_baseline` are total supplementary records emitted by bwa-mem3 and the baseline, and `count_mismatch` is the number of templates whose supplementary count differs. The [divergence catalog](../whats-different/equivalence.md#declared-divergence-catalog) explains what each kind of drift is and its budget. The suite's [methodology](https://github.com/fg-labs/bwa-mem3-bench/blob/main/results/methodology.md#instance-types) lists the instance types behind each architecture and the SIMD path each one runs.

This table and the divergence catalog are generated from the benchmark database; do not edit them by hand. After a new release is collected, regenerate both and replace the content between the `FG-DIVERGENCE-CATALOG` / `FG-RELEASE-TABLE` markers.

<!-- FG-RELEASE-TABLE:start -->
| release | sample | concordance_% | supp_query | supp_baseline | count_mismatch |
| --- | --- | --- | --- | --- | --- |
| v0.2.0 | meth-twist-emseq-5M | 98.8852 | 0 | 0 | 0 |
| v0.2.0 | panel-twist-5M | 100.0000 | 186946 | 186946 | 0 |
| v0.2.0 | smoke-1M | 100.0000 | 1455 | 1455 | 0 |
| v0.2.0 | smoke-meth | 98.8573 | 0 | 0 | 0 |
| v0.2.0 | wes-5M | 100.0000 | 5118 | 5118 | 0 |
| v0.2.0 | wgs-5M | 100.0000 | 49686 | 49686 | 0 |
| v0.2.1 | meth-twist-emseq-5M | 98.8852 | 0 | 0 | 0 |
| v0.2.1 | panel-twist-5M | 100.0000 | 186946 | 186946 | 0 |
| v0.2.1 | smoke-1M | 100.0000 | 1455 | 1455 | 0 |
| v0.2.1 | smoke-meth | 98.8573 | 0 | 0 | 0 |
| v0.2.1 | wes-5M | 100.0000 | 5118 | 5118 | 0 |
| v0.2.1 | wgs-5M | 100.0000 | 49686 | 49686 | 0 |
| v0.2.2 | meth-twist-emseq-5M | 98.8773 | 0 | 0 | 0 |
| v0.2.2 | panel-twist-5M | 99.9414 | 187039 | 186946 | 199 |
| v0.2.2 | smoke-1M | 99.9460 | 0 | 0 | 0 |
| v0.2.2 | smoke-meth | 98.8429 | 0 | 0 | 0 |
| v0.2.2 | wes-5M | 99.9996 | 5123 | 5118 | 5 |
| v0.2.2 | wgs-5M | 99.9893 | 49926 | 49686 | 256 |
<!-- FG-RELEASE-TABLE:end -->

## Links

- GitHub: <https://github.com/fg-labs/bwa-mem3-bench>
- License: MIT

---

**See also:**
[Performance Overview](overview.md) ·
[SIMD dispatch matrix](simd-dispatch.md) ·
[Equivalence with bwa-mem2](../whats-different/equivalence.md) ·
[Release process](../developer-guide/release.md)
