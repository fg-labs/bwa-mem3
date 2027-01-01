# Performance Improvements

This page covers the performance work carried in bwa-mem3 on top of upstream
bwa-mem2. Almost every change listed here is a throughput, memory, or
supporting (test/hardening/cleanup) change that preserves the aligner's output;
the one exception is the deterministic
tie-break ordering in [#123](https://github.com/fg-labs/bwa-mem3/pull/123),
which can reorder equal-scoring alignments relative to upstream (see
[Equivalence with bwa-mem2](equivalence.md) for the full, audited list of where
bwa-mem3 output diverges).

For a reader-friendly grouping of *what drives the speedup* — by machine
architecture, hot-path rewrite, indexing, allocation/I/O, and build-time — see
[Performance → Overview](../performance/overview.md). For current benchmark
numbers across architectures and workloads, see
[Benchmarks](../performance/benchmarks.md), the canonical
source of truth for benchmark methodology and results.

## Lockstep SMEM batching (PR #33)

Seeding in bwa-mem2 advances one read's SMEM walk at a time. Because each
forward/backward extension step issues a random access into the `cp_occ`
checkpoint array (~4 GB for human genome), the CPU stalls on cache misses
between steps. Lockstep batching advances `SMEM_LOCKSTEP_N` reads' SMEM walks
in slot-interleaved round-robin order so that the out-of-order engine can
overlap the `cp_occ` cache-miss loads for read _i+N_ with the compute-bound
walk of read _i_.

Each read slot (`BatchSlot`) carries its own `prev[]` walk buffer and
`match_buf[]` reorder buffer. A tight recycling loop assigns finished slots to
the next unprocessed read immediately. The match-emit cursor enforces
input-index order so output is byte-identical to scalar. `SMEM_LOCKSTEP_N` is
compile-time tunable; `N=1` dispatches to the unchanged scalar path for
bisection. The runtime SMEM width is 12 on Linux, 10 on Intel, 32 on AMD Zen 5
(see "Zen 5 lockstep widths" below) and 16 on Apple silicon; `SMEM_LOCKSTEP_N` is
the compile-time floor (10 on every build but Apple silicon's). The opt-in
`BWA3_SMEM_LOCKSTEP_PROBE` keeps its floor of 16. The Linux widths replaced 16
([PR #845](https://github.com/fg-labs/bwa-mem3/pull/845)) after a re-sweep on
hg38 (5M-pair WGS slice, `-t 16`, CPU user+sys, clang 19.1.7, paired-end /
single-end): width 12 measured −0.12% paired-end on Graviton 4 (arm64, NEON),
−0.67% / −0.40% on EPYC 9R14 (Zen 4, x86-64) at AVX-512BW and −0.01% / −0.34% at
AVX2, and −0.20% / −0.05% on EPYC 7R13 (Zen 3, x86-64, AVX2); width 10 measured
−0.86% / −0.99% on Xeon 8488C (Sapphire Rapids, x86-64, AVX-512BW). Width 24 was
slower on every host.

Measured improvement on 150 bp NovaSeq WGS (1M pairs, hg38, Graviton3 r7g.4xlarge,
8 threads): **−6.1% wall time** (82 s → 77 s). The `backwardExt` hot
`cp_occ` load share dropped from 65.5% to 53.3% of function time — direct
evidence that the OoO engine is overlapping cross-slot loads. On 300 bp MiSeq
reads the workload is SW-dominated (~85% of cycles in kswv kernels) and the
SMEM improvement is within noise; parity holds.

Supersedes PR #15 (cross-read `_mm_prefetch` shape), which regressed on
Graviton3.

## Third-pass re-seeding lockstep width (PR #514)

The third seeding pass (`bwtSeedStrategy` occurrence-bounded re-seeding) has its
own lockstep driver, overlapping `BWTSEED_LOCKSTEP_N` reads' forward-extension
walks so their `cp_occ` cache misses issue together. Since
[#530](https://github.com/fg-labs/bwa-mem3/pull/530) it is on by default on every
platform and at every thread count (`BWA3_BWTSEED_LOCKSTEP=0`/`1` pins it). x86
used to turn it off whenever `-t` exceeded the physical core count, on the theory
that a busy SMT sibling hides the same latency; at the depth-24 default it does
not. Turning it on at `-t` = 2× physical cores cut whole-aligner wall on every SMT
host measured, with byte-identical alignment records at fixed `-t`/`-K` (headers
excluded). Wall change, lockstep off → on, on 5M-pair WGS and WES slices (150 bp
paired, hg38; AVX2 build; 5–7 interleaved reps per arm):

| Host | CPU | Threads / physical cores | WGS | WES |
|---|---|---|---|---|
| c6a.4xlarge | AMD Zen 3 | 16 / 8 | −8.2% | −7.2% |
| c7i.4xlarge | Intel Sapphire Rapids | 16 / 8 | −9.6% | −8.2% |
| c6a.8xlarge | AMD Zen 3 | 32 / 16 | −8.2% | −7.2% |
| c7i.8xlarge | Intel Sapphire Rapids | 32 / 16 | −8.9% | −8.3% |

Other SMT microarchitectures (for example Zen 4 with
SMT) and oversubscription beyond `-t` = 2× physical cores were not measured for
speed; output identity there rests on the driver's SMEM-order parity design, not
on a measurement. `test/regression/bwtseed_lockstep_driver_identity.sh`
pins the scalar driver in CI and checks it against the default.

Its depth is a distinct knob from the phase-2 SMEM width above. The default is
**24** (32 on AMD Zen 5, see "Zen 5 lockstep widths" below; 48 on Apple silicon,
see "Apple silicon bwtSeed depth" below), resolved at startup
into a runtime value. Measured whole-aligner wall on a
5M-read WGS slice (150 bp paired NovaSeq reads, hg38), each host at threads ≤
physical cores (held fixed so the sweep compares depths, not thread regimes),
sweeping the depth via
`BWA3_BWTSEED_LOCKSTEP_N` on a single binary per host:

| Host | SIMD tier | Threads | Best depth | Δ vs depth 8 |
|---|---|---|---|---|
| Intel Sapphire Rapids (c7i.8xlarge, 16 cores) | avx512bw | 16 | ~24 (flat plateau to 64) | −1.8% |
| AMD Zen 4 (c7a.8xlarge, 16 cores) | avx512bw | 16 | 24 (peak, rolls off after) | −1.7% |
| AWS Graviton4 (c8g.4xlarge, 16 cores) | neon | 16 | ~16–24 | −0.8% |
| Apple M3 Ultra (20 perf cores) | neon | 8 | ≥24 | −2.2% |
| Apple M2 Max (8 perf cores) | neon | 8 | flat | ~0% (no regression) |

24 is a win or neutral on all of them; Zen 4 rolling off past 24 caps a portable
default there. At a fixed `-t`/`-K` (equal thread count and identical `-K` batch size,
so batch boundaries and `mem_pestat` are unchanged), the **alignment records** are
byte-identical across depths — the depth changes only how forward-extension walks are
batched within a run, not which seeds are emitted; the header block is not part of this
claim. Verified on the same 5M-read WGS parity workload by parity tests
(lockstep == scalar at depths 8 / 24 / 64) and a whole-genome alignment-record
md5 gate matching the prior depth-8 output on x86 (clang-19, avx512bw tier) and arm64
(NEON). So it is safe to tune per host.

| Variable | Effect |
|---|---|
| `BWA3_BWTSEED_LOCKSTEP_N=<n>` | Pin the third-pass lockstep depth to `<n>` (1–64). A value above 64 is clamped; a non-positive or malformed value is reported to stderr and ignored (the host default is used). An unset or empty value (`BWA3_BWTSEED_LOCKSTEP_N=`) silently keeps the host default (24; 32 on AMD Zen 5, see "Zen 5 lockstep widths" below; 48 on Apple silicon), with no message. |
| `BWA3_BWTSEED_LOCKSTEP=0`\|`1` | Force the third-pass lockstep driver off / on (default: on). |
| `BWA3_BWTSEED_BWD_START=0`\|`1` | Force the third-pass lockstep walks' right-to-left start off / on. An unset or empty value keeps the host default, which depends on the CPU and the index layout; any other value is reported (`[W::bwa-mem3] ignoring BWA3_BWTSEED_BWD_START=… (expected 0 or 1)`) and the host default applies. See "Right-to-left start of the third-pass walks" below. |

### Right-to-left start of the third-pass walks

A third-pass walk cannot end before it is minSeedLen bases long, except at an N or the read end, and it ends at that length unless its interval there still holds `max_intv` rows or more. So a lockstep walk whose first minSeedLen bases are all ACGT finds their interval right to left: the seed jump table's entry for the last bases, then k-only backward steps, each computing one base's count where a forward step computes all four. It walks forward only when that interval still holds `max_intv` rows or more. After such a walk the read's next walk starts forward, until a forward walk ends at minSeedLen bases, since repeats cluster within a read. The start reads the seed jump table, so with no table (`BWA3_BWTSEED_JUMP=0`) every walk starts forward; the scalar driver (`BWA3_BWTSEED_LOCKSTEP=0`) always walks forward. The `-v 3` startup line reports the setting, where it came from, and `n/a (scalar driver)` or `inactive: no seed jump table` when the start cannot run.

It gives the same seeds in (rid, m, n, k, s) as the forward walk, so output is the same either way by design ([#839](https://github.com/fg-labs/bwa-mem3/pull/839)). A seed it ends with keeps a stale `l`, which nothing after seeding reads (see [equivalence](equivalence.md)). `bwtseed_lockstep_parity_test` checks both settings against the scalar driver and the reference walk on every case, the brute-force seeding oracle checks both, and `bwtseed_lockstep_driver_identity.sh` compares whole runs with the start at the host's setting and pinned to the other one against the scalar driver.

**Default.** With `--compact-occ` it is on for every CPU except an Intel Mac. On the default layout it is on for Intel (CPUID vendor `GenuineIntel`), for arm64 Linux, and for AMD (`AuthenticAMD`) when the active SIMD tier is AVX2 or AVX-512BW (Zen 3, Zen 4, Zen 5, including a Zen 4/5 run with `BWAMEM3_FORCE_TIER=avx2`); it is off for AMD below the AVX2 tier, which has not been measured (and which `mem` refuses on x86 in any case), and for any other x86 vendor. On macOS it is on for Apple silicon on both layouts, and off on an Intel Mac, which has not been measured. The arm64 rules key on the CPU, so a forced scalar kernel tier does not turn the start off there. These rules carry each measured CPU (below) over, unmeasured, to the rest of its vendor and tier: other Intel generations, other 64-bit Arm cores, other AMD families at the same tier.

**Measurements.** The same binary with the start on against off, clang 19.1.7 (x86 builds with functions aligned to 64 bytes), user+sys CPU, median of paired reps, negative = less CPU with the start on; hg38 5M-read WGS slice paired- and single-end at `-t 16`, then chr21 real paired-end at `-t 8`, in that order:

- `--compact-occ`: Intel Xeon 8488C (Sapphire Rapids, AVX-512BW, 6 reps) −0.18 / −0.25 / −2.91%; AMD EPYC 9R14 (Zen 4, AVX-512BW, 12 reps) −0.10 / −0.29 / −1.80%; Zen 4 forced to AVX2 (6 reps) +0.11 / +0.58 / −2.11%; AMD EPYC 7R13 (Zen 3, AVX2, 6 reps) +0.02 / −0.41 / −1.89%; Graviton 4 (NEON, 8 reps) −0.18 / −0.25 / −1.07%.
- Default layout: Intel (12 reps) +0.17 / +0.06 / −1.37%; Zen 4 (12 reps) −0.66 / +0.03 / −0.77%; Zen 4 forced to AVX2 −0.38% (12 reps) / −1.32 / −0.95% (6 reps); Zen 3 (6 reps) −0.32 / −0.31 / −0.82%; Graviton 4 (6 reps) −0.14 / −0.20 / −0.23%.
- `mem --meth` (5M-pair EM-seq slice on the hg38 `--meth` index, `-t 16`): Intel (6 reps) +0.04%, Zen 4 (12 reps) −0.57%, Graviton 4 (6 reps) +0.07%.
- The compact layout's forward step no longer branches on the base, so on x86 with `--compact-occ` the start saves less than when it was first measured (then about 1% on the WGS slice and 4% on chr21 reads on Sapphire Rapids). Zen 5 has not been re-measured on this code.
- macOS (hg38 5M-read WGS slice single- and paired-end, in that order; `-t 16` on the M5 Ultra, `-t 14` on the M3 Ultra): Apple M5 Ultra default layout −0.94 / −0.55% (8 of 8 reps faster in each), with `--compact-occ` −0.44 / −0.21%; Apple M3 Ultra default layout −0.90 / −0.27%, with `--compact-occ` −0.16 / −0.22% (16 reps, noisier).

Peak memory is unchanged.

### Apple silicon bwtSeed depth

Builds for Apple silicon (Arm macOS, NEON tier) default the third-pass depth to
**48**; every other build keeps 24. The depth is a compile-time default there, so
`BWA3_BWTSEED_LOCKSTEP_N` still overrides it. Measured 48 against 24 on hg38 with
the 5M-read WGS slice (150 bp reads), interleaved reps with the arm order rotated,
clang 19.1.7, user+sys CPU (negative = less time with 48):

| Host | Threads | Mode | Reps | CPU at 24 → 48 | Paired CPU (reps faster) | Paired wall |
|---|---|---|---|---|---|---|
| Apple M5 Ultra | 16 | single-end | 6 | 86.34 → 86.09 s | −0.29% (4/6) | −0.18% |
| Apple M5 Ultra | 16 | paired-end | 6 | 235.10 → 234.68 s | −0.13% (5/6) | −0.17% |
| Apple M3 Ultra | 14 | single-end | 8 | 91.41 → 91.15 s | −0.21% (8/8) | −0.30% |
| Apple M3 Ultra | 14 | paired-end | 2 | 252.33 → 251.59 s | −0.29% (2/2) | −0.28% |
| Apple M2 Max | 6 | single-end | 8 | 96.31 → 95.63 s | −0.63% (7/8) | −0.57% |
| Apple M2 Max | 6 | paired-end | 8 | 274.25 → 274.06 s | −0.05% (4/8) | +0.16% |

The alignment records were identical in every run. These are small effects. The
M2 Max ran on a busy laptop, where the paired-end run cannot resolve anything
below about 2%. An earlier, more contended M3 Ultra run read +0.9% paired-end,
and that did not reproduce. Peak RSS was unchanged on these short-read runs
(within 0.02 GB). Each worker's third-pass match buffer grows with the depth times
the batch's longest read, so on long reads (tens of kb and up) depth 48 holds
about twice the scratch memory of 24: set `BWA3_BWTSEED_LOCKSTEP_N` lower there
if memory is tight.

## Zen 5 lockstep widths ([PR #588](https://github.com/fg-labs/bwa-mem3/pull/588))

On AMD Zen 5 CPUs, both lockstep seeding widths now default to **32**: the
phase-2 SMEM width (12 on other Linux hosts, 10 on Intel, 16 on Apple silicon)
and the third-pass bwtSeed width (24 elsewhere, 48 on Apple silicon). The CPU is
identified once at startup with CPUID: an `AuthenticAMD`
vendor, family 1Ah, and a Zen 5 model (00h–2Fh, 40h–4Fh, 60h–7Fh or D0h–D7h,
the ranges the Linux kernel assigns to Zen 5). Family 1Ah also holds Zen 6
(models 50h–5Fh, 80h–AFh, C0h–CFh, D8h–EFh); Zen 6, any other family-1Ah model,
and every other host keep those widths: SMEM 12 on Linux (10 on Intel) and 16 on
Apple silicon, bwtSeed 24 (48 on Apple silicon). Precedence, highest first: an
explicit
`BWA3_SMEM_LOCKSTEP_N` / `BWA3_BWTSEED_LOCKSTEP_N` pin, then (SMEM only) the
opt-in `BWA3_SMEM_LOCKSTEP_PROBE` startup probe, then this host default, then the
compile-time default. If the opted-in probe cannot measure, the SMEM width falls
back to the host default. The host default only raises a width and is clamped to
the build's `SMEM_LOCKSTEP_N_MAX` / `BWTSEED_LOCKSTEP_N_MAX`. At `-v 3` the
startup log names each width's source (`env pin`, `startup probe`,
`host default`, or `default`).

The widths only change how reads are batched, so output is unchanged: record md5
(non-`@PG`) and record count matched the then 16 / 24 default on the 5M-pair WGS
and WES slices on AMD Zen 5 and AWS Graviton 4, also under both `--compat`
targets. Whole-aligner wall at `-t 16` on 16 cores without SMT, clang 19.1.7,
mean paired difference of interleaved reps ± its standard error, against the
same build with the 16 / 24 defaults of the time (before the per-CPU SMEM
widths above; negative = faster):

| host | tier | widths | WGS | WES |
|---|---|---|---:|---:|
| AMD Zen 5 (x86-64) | AVX-512BW | 32 / 32 | −1.26 ± 0.16% (12 reps) | −1.59 ± 0.48% (12 reps) |
| AWS Graviton 4 (arm64), control | NEON | 16 / 24 (unchanged then) | −0.02 ± 0.01% (8 reps) | — |

The Graviton 4 row was a control: its widths did not change in that A/B, so it
shows the noise floor rather than a width effect (Graviton 4 now runs SMEM width
12; see the lockstep section above). AMD Zen 4 (x86-64, AVX-512BW tier) does not
gain: SMEM width 24 measured +0.4% and 32 measured +0.7% on WGS (6 reps, ±0.5%,
within noise), so the default is keyed on the CPU rather than on x86 or the SIMD
tier. AWS Graviton 4 (arm64, NEON tier) is flat from SMEM width 16 to 32 on WGS
and best at 16 / 24 on WES (measured before width 12 existed). Intel was not
measured at 32 (its SMEM width of 10 is measured in the lockstep section above),
and Zen 5c (which shares the Zen 5 model ranges, so it gets 32 / 32) was not
measured. The opt-in probe stays opt-in, and its floor stays 16, so it never
picks the 10 or 12 of the per-CPU host defaults: it picks the per-access latency
knee (16, 16 and 32 on three Zen 5 startups), not the wall optimum of 32.

Memory: each worker thread keeps grow-only lockstep scratch proportional to the
width times the longest read seen (two SMEM buffers per slot for the phase-2
driver, one for bwtSeed). On Zen 5 that scratch is 8/3× (SMEM) and 4/3× (bwtSeed)
the 12 / 24 default of other Linux hosts. It is small for short reads; for very long reads, pin
`BWA3_SMEM_LOCKSTEP_N` / `BWA3_BWTSEED_LOCKSTEP_N` lower to cap it.

## Batched `-H` header ingestion (PR #49, closes issue #37)

Passing a large header file via `-H <file>` re-ran `strlen` on the growing
header string and called `realloc` on every input line, making ingestion O(n²)
in the number of header lines. For a ~70 MB / ~1.5 M-line header (reported in
upstream [bwa-mem2#204](https://github.com/bwa-mem2/bwa-mem2/pull/204)) this
caused runtimes exceeding 10 minutes before alignment started.

The fix introduces `bwa_insert_header_file`, a batched helper that reads the
`@`-prefixed lines into a single growable buffer in one pass, escaping each
retained line in place as soon as it is complete (so a trailing backslash on
one line can never consume the separator before the next), then joins the
result onto the existing header with a single realloc rather than one per
retained line. It reads line by line rather than sizing the buffer with
`fseek`/`ftell`, so it also works on a non-seekable `-H` stream (a pipe,
`/dev/stdin`, or `-H <(...)` process substitution) — where `ftell` returns
`-1` and the earlier size-first approach silently discarded the whole header
file. A single header line longer than a 64 KiB budget is rejected with a
fatal error rather than silently truncated. A regression test
(`test/header_insert_test.cpp`) diffs the batched path against the pre-patch
per-line baseline across the supported edge cases, including the oversize-line
rejection.

## libsais FM-index construction (PR #57)

`bwa-mem3 index` now builds the FM-index using
[libsais v2.9.1](https://github.com/IlyaGrebnov/libsais) (Ilya Grebnov)
instead of the sais-lite (Yuta Mori saisxx) library that bwa-mem2 inherited.
libsais is actively maintained, supports OpenMP-parallel induced sorting, and
produces a byte-identical FM-index. An index built by `bwa-mem2 index` is read
without re-indexing; a `bwa` (v1) index uses a different format and must be
converted with [`bwa-mem3 convert-index`](../cli/convert-index.md)
([#1049](https://github.com/fg-labs/bwa-mem3/pull/1049)) or rebuilt with
`bwa-mem3 index` (see
[Coming from bwa or bwa-mem2](../getting-started/migrating.md)).

For a human reference (GRCh38 + decoys), libsais reduces indexing wall time
and peak memory vs sais-lite. Exact numbers depend on thread count and
available RAM; see the PR body for measurements on Graviton3. References over
~1.07 Gbp no longer go through libsais: see the next section.

## Batched suffix sort for large references (PR #1034)

Above ~1.07 Gbp a suffix array needs 64-bit entries, one for each base of both
strands. `bwa-mem3 index` now sorts the suffixes of such a reference in eight
batches (`src/blockbwt.c`) and keeps only the BWT and the samples that go into the
index ([#1034](https://github.com/fg-labs/bwa-mem3/pull/1034)). The index files are
byte-identical to those built from a suffix array: compared on GRCh38, plain and with
`--meth`, on an Apple M3 Ultra (arm64, NEON) and an Intel Xeon Platinum 8488C (x86-64,
AVX2 build floor, AVX-512BW kernels), and by CI on small references. Other hosts have
not been compared at that size. For `--meth`, whose seed index has twice the text, the
seed is built this way from ~0.54 Gbp.

Measured on GRCh38 on the M3 Ultra (arm64, NEON), the `--meth` figures from one run.
"Before" for `--emit-unpacked-ref` is the same build forced onto a suffix array:

| Build | Threads | Wall time, before | after | Peak memory, before | after |
|---|---|---|---|---|---|
| `index` | 16 | 106 s | 38 s | 54.0 GiB | 16.7 GiB |
| `index` | 8 | 113 s | 58 s | | |
| `index --emit-unpacked-ref` | 16 | 96 s | 44 s | 54.1 GiB | 16.8 GiB |
| `index --meth` | 16 | 314 s | 154 s | 108.0 GiB | 35.3 GiB |

Peak memory is the peak footprint that macOS reports; the maximum resident set size
may be higher, as it includes pages freed since. These figures are for the default
`-u 3`: a denser sample of the suffix array is held in memory during the build, so
the saving shrinks, and at `-u 0` there is none (chr1-6 at `-t 8` on arm64: a peak of
22.5 GiB, against 20.7 GiB through a suffix array).

On the Xeon (Sapphire Rapids, x86-64, 16 vCPUs, clang 19.1.7; the sort is compiled for
AVX2), where memory is the maximum resident set size:

| Build | Threads | Wall time, before | after | Peak memory, before | after |
|---|---|---|---|---|---|
| `index` | 16 | 169 s | 63 s | 55.5 GiB | 16.6 GiB |
| `index` | 8 | 172 s | 82 s | 55.5 GiB | 16.5 GiB |
| `index --emit-unpacked-ref` | 16 | | 65 s | | 16.6 GiB |
| `index --meth` | 16 | | 234 s | | 34.2 GiB |

The sort compares suffixes, so unlike libsais it does more work on a repetitive
reference. On the same M3 Ultra at `-t 16`, a highly repetitive synthetic one of
1.2 Gbp took 59 s rather than 37 s, and about 3.6 times the CPU time, with a peak of
6.7 GiB rather than 21.8 GiB. On the Xeon it took 112 s rather than 56 s, and about
2.5 times the CPU time. A reference with long near-identical copies, such as two
haplotypes in one FASTA, may take about twice the CPU time: that is extrapolated from
a small synthetic run, and has not been measured on a genome.

## Consolidated mapping speedups (PR #58)

PR #58 is a multi-phase performance audit of bwa-mem2's hot path, squashed and
rebased onto `main`. It incorporates improvements across five subsystems:

- **ksw2 banded SW** — tuned the band extension loop to reduce redundant
  computation in the common case.
- **SMEM lockstep batching** — additional refinements on top of PR #33.
- **SAL prefetch** — prefetch hints for the suffix array lookup hot path.
- **SAM record building** — reduced per-record allocation in the text
  formatting path.
- **PGO build** — the profile-guided optimization targets (see also
  [Performance → PGO build](../performance/pgo.md)) are included in this
  suite.

On the smoke-1M workload (1M PE 150 bp reads, hg38, Graviton3 r7g.4xlarge, 16
threads, warm page cache), this PR contributed the largest single-step wall
time reduction in the `main` branch's performance history. Benchmark details
are maintained under [Benchmarks](../performance/benchmarks.md).

## Chaining and extension setup

Byte-identical changes to the path between seeding and extension. Each keeps the
code it replaces reachable as a fallback and pins itself against it. Output was
verified identical (md5 of the non-`@PG` records) to the previous `main` on 5M-pair
WGS and WES slices (150 bp paired, hg38) at the default scoring, `-A 2`, `-B 6` and
`-O 8 -E 2`, on AMD Zen 3 (AVX2 build) and AWS Graviton 4 (NEON), and on three
`--meth` datasets on Graviton 4.

- **Run-length ungapped walk.** The ungapped fast path's score walk steps one
  mismatch at a time instead of one base at a time: between mismatches the score
  rises strictly, so a run's maximum is its last value. Outside the scoring
  envelope where that holds (`a > 0`, `b >= 0`, positive start score) the
  per-base walk runs. Cross-checked against the per-base walk under the opt-in
  `BWA_MEM3_DEBUG_UNGAPPED_XCHECK` build.
- **Pass-3 kept-set index.** The post-extension sweep that drops seeds contained
  in an earlier alignment answers each seed from an index over the kept seeds'
  alignments, instead of scanning every alignment of the read. If a kept
  alignment is ever purged the read falls back to the scan. Cross-checked against
  the scan under `BWA_MEM3_DEBUG_P3_XCHECK`.
- **`cal_max_gap` memo.** The per-seed reference-window derivation reads the
  maximum gap from a per-thread table over query lengths, keyed on the scoring
  options.
- **Flat chaining index.** Seed chaining finds each seed's closest chain in a
  sorted array of chain keys, each packing a chain's position and its index
  into one 64-bit word, with a branchless binary search instead of the B-tree
  probe. Where the B-tree's answer depends on its node layout (two chains with
  the same position) or a read has more than `BWA3_CHAIN_FLAT_CAP` chains, the
  read is replayed through the unchanged B-tree path.
- **Per-seed chaining helpers inlined ([PR #664](https://github.com/fg-labs/bwa-mem3/pull/664)).** A resolved
  seed passes through `chain_add_seed`, then usually either the flat index's
  insert or the B-tree fallback. A read the flat index declines is replayed
  through the B-tree, so its seeds up to and including the declined one pass
  through both. These three helpers were declared `inline`, but clang kept them
  out of line, so a seed on the usual path paid two calls. They are now
  `always_inline`. On the 5M-pair WGS slice at `-t 16` (clang 19, 10
  interleaved rounds) the chaining stage drops
  7.4 % on AMD Zen 4 (AVX-512BW) and 9.1 % on Graviton 4 (NEON), and wall time
  0.56 % and 0.43 %, with identical output.

A run that ends on an error raised while aligning does not print the statistics `BWA3_CHAIN_STATS` prints at exit ([`mem`](../cli/mem.md#read-inputs)).

| Variable | Effect |
|---|---|
| `BWA3_CHAIN_STATS=1` | Print, once at exit, how the chaining, Pass-3 and contained-seed-skip fast paths resolved (`[chain-stats] …`): reads indexed, reads that fell back, Pass-3 queries answered by bucket walks, by full scans over a range too wide to walk (`p3_linear_scans`, whatever the set's size) and by scans of a kept set too small to hash over a narrower range (`p3_small_scans`), reads the flat chaining index handed to the B-tree (equal positions, or over the cap; the cap count also includes a seed position outside [0, 2^43), which no real genome reaches), how the staged extension (the default contained-seed extension skip) resolved the seeds it held back (`staged_deferred` held back, of which `staged_purged` were discarded by the containment purge without being extended and `staged_late` ran in a second batch; `staged_batches`, the second batches run; `staged_full_reads`, reads paused because a kept alignment had no bounds, which sends the purge to its fallback scan; `staged_hash_chains`, chains that reached 16 distinct seed diagonals with a further seed to test, whose held-back test moved to a hash set), how the two-wave deferral that `BWA3_EXT_STAGED=0` selects resolved its deferred seeds (`contained_deferred`, of which `contained_purged` had their banded-SW skipped and `contained_extended` ran in the second batch), and the chain-count cap the flat index applied after any clamp (`flat_cap`, `BWA3_CHAIN_FLAT_CAP` or its default). Measurement only; output is unchanged. |
| `BWA3_EXT_STAGED=0` | (Any value starting with `0`.) Replace the staged extension (the default contained-seed extension skip: a seed on the diagonal of an earlier seed of its chain is held back, and on a read longer than `BWA3_EXT_WIDE_MINLEN` (151) bases every seed but its chain's first; the containment purge discards most of them unextended, and once it is about to keep one, the read's remaining held-back seeds are extended in a second batch, up to `BWA3_EXT_WAVES` of them) with the two-wave deferral it replaced, which defers only seeds strictly contained in a longer same-diagonal seed of their chain and runs only inside its proof's scoring envelope (non-negative `-A`). Kept as the regression scripts' reference leg. Both paths are byte-identical to `--keep-contained-ext` by design (see [`--keep-contained-ext`](../cli/mem.md#--keep-contained-ext--opt-out-of-the-contained-seed-extension-skip)). Measured: on an Apple M2 Max (arm64, NEON tier, Apple clang 21.0.0), each path, and `--keep-contained-ext`, gave records identical to those of the build before the staged extension on chr21, E. coli and phiX reads. `test/regression/staged_ext_byte_identity.sh` requires the three to match byte for byte on phiX-derived fixtures in CI (Linux x86_64, AVX2 tier, clang-19). |
| `BWA3_EXT_WAVES=<n>` | Under the staged extension, the number of second batches that finish the reads the containment purge paused on (default 3 on aarch64, 1 on x86, where the extra batches cost more than they save: on 1M long single-end HG002 reads at `-t 16` (clang 19.1.7), 3 batches against 1 took AWS Graviton 4 (NEON) CPU -1.0% and Intel Sapphire Rapids (AVX-512BW) +0.6%; a read of at most `BWA3_EXT_WIDE_MINLEN` bases, 151 by default, always finishes in the first, since on 150 bp WGS the extra batches cost more than they save). Each batch but the last extends only the seed each read paused on; the purge then resumes the read and often discards the next held-back seed unextended, inside the alignment just made. The last batch extends every held-back seed left. On 20k HG002 single-end reads of 53-1040 bp, 3 batches extend 1.5% fewer seeds than 1. Set it explicitly to choose the same count on every host. `0` holds no seed back: every seed is extended in the main batch, and the containment purge discards the same seeds after extension (the same extension work as `--keep-contained-ext`). Unset or empty keeps the default. A malformed or negative value is reported (`ERROR: BWA3_EXT_WAVES="…" is not a non-negative integer; using 3.` on aarch64, `using 1.` on x86) and takes the default. It only chooses between exact paths, so output is the same either way by design; `staged_ext_byte_identity.sh` requires `0`, `1`, `2` and `3` to match `--keep-contained-ext` byte for byte in CI (Linux x86_64, AVX2 tier, clang-19). |
| `BWA3_EXT_WIDE_MINLEN=<n>` | Under the staged extension, a read longer than `n` bases (default 151) holds back every seed but its chain's first, not only the seeds on the diagonal of an earlier seed of their chain. On long reads the first seed's extension usually covers the chain's other seeds, so the containment purge discards them unextended: on 20k HG002 single-end reads of 53-1040 bp (mean 241) it removes 12.4% of the extension jobs (a count of the work done, so the same on every host and SIMD tier). On the 1M-read set those reads come from (hg38, `--compat=bwa-mem2 -t 16`, clang 19.1.7) it cut CPU by 13.6% on AWS Graviton 4 (NEON), 7.4% on AMD Zen 4 (AVX-512BW), 7.5% on Intel Sapphire Rapids (AVX-512BW) and 7.6% on AMD Zen 3 (AVX2); on 150 bp WGS (a 5M-read hg38 slice, single-end and pairs) it does not fire, and CPU was unchanged within noise on every host measured. On 150 bp WGS reads it would pause more reads for the second batch than it saves (0.8% more extension jobs on single-end), hence the length gate. The default is 151 rather than 150 so that 2x151 WGS also keeps the same-diagonal rule: on the 5M-read 150 bp slice with the wider rule forced on (`BWA3_EXT_WIDE_MINLEN=149`, the rule a 151 bp read would otherwise take), CPU rose 0.3-0.4% on Graviton 4 (NEON) and Intel Sapphire Rapids (AVX-512BW), single-end and pairs (hg38, `mem -t 16 -K 100000000`, clang 19.1.7). The wider rule starts at 152 bp. The same length also decides which reads may take more than one second batch (`BWA3_EXT_WAVES`, below): a read of at most `n` bases always finishes in the first. So `0` applies the wider hold-back and the later batches to every read, and a large value turns the wider hold-back off and keeps every read to one second batch. With the default batch count, the wider hold-back and the batches together cut CPU on the same 1M long reads (hg38, `mem -t 16 -K 100000000`, clang 19.1.7) by 15.9% on AWS Graviton 4 (NEON, 3 batches) and 8.3% on Intel Sapphire Rapids (AVX-512BW, 1 batch), and left the 5M-read 150 bp WGS slice within noise on both (single-end and pairs). Unset or empty keeps the default; a malformed or negative value is reported (`ERROR: BWA3_EXT_WIDE_MINLEN="…" is not a non-negative integer; using 151.`) and takes the default. It only chooses between exact paths, so output is the same either way by design; `staged_ext_byte_identity.sh` checks `0` against `--keep-contained-ext`. |
| `BWA3_P3_FORCE_FALLBACK=1` | **Test only; off by default; do not set it in production.** Makes Pass 3 treat the first seed it keeps in each read as a kept alignment with no bounds, so the rest of the read takes Pass 3's original fallback scan and, under the staged extension, pauses there to have the held-back seeds ahead extended first (`staged_full_reads`). Real input never reaches that pause; this switch exists so `test/regression/staged_ext_byte_identity.sh` can. The forced alignment keeps its bounds, so the scan does not read past it into held-back seeds: the switch exercises the pause and resume, not the case that makes the pause necessary. The fallback scan answers exactly as the kept-set index does, so output is the same either way by design. Measured: against the same baseline, host and reads, it gave identical records; that script requires it to match `--keep-contained-ext` in CI (Linux x86_64, AVX2 tier, clang-19). It slows the run. |
| `BWA3_CHAIN_FLAT_CAP=<n>` | Largest number of chains a read may have on the flat chaining index before it is replayed through the B-tree (default 512, bounding the index's O(n) sorted insert). `0` sends every read to the B-tree. The ceiling is 2^20 (1048576), the most chains the index's packed key can number; a larger value, including one too large to parse, is clamped to it with a warning to stderr. A malformed or negative value is reported to stderr and the default used. The cap cannot change output by design: where chain positions are distinct the flat index returns the same closest chain as the B-tree probe and lists the chains in the same ascending-position order, and a read that reaches the cap is replayed from its first seed through the unchanged B-tree path with its seed pool cleared, so the cap only chooses which of two equivalent paths chains a read. Whole-aligner output was measured byte-identical at two caps only: the default, against its base, on the 5M-pair WGS slice (HG00096, hg38) on AWS Graviton 4 (NEON) and AMD Zen 4 (AVX-512BW, and AVX2 forced) ([PR #642](https://github.com/fg-labs/bwa-mem3/pull/642)); and `0`, against the previous commit, on the 5M-pair WGS slice on AMD Zen 5 (AVX-512BW; the [PR #586](#lockstep-flush-and-unique-result-sorts-pr-586) runs below). `test/regression/chain_flat_replay_identity.sh` compares caps `0`, `1`, `3`, `1048576` (the ceiling) and `2000000` (clamped) byte for byte with the default cap on a generated 300 kb fixture whose reads force the cap replay at `1` and `3` (`0`, `1` and `3` also under `--seed-order local-longest` and `--meth`), and caps `0` and `3` on simulated chr22 reads. CI runs it on Linux x86-64 (AVX2 build), and the fixture part again under ASAN and the debug-macro build. |

## Hot data-dependent branches ([PR #584](https://github.com/fg-labs/bwa-mem3/pull/584))

Hardware counters and instruction-based sampling (IBS) on AMD Zen 5 (x86-64,
AVX-512BW tier, clang 19.1.7, the 5M-pair WGS slice below at `-t 16`) showed
about a fifth of dispatch slots unfilled by the frontend, most of it the refetch
after a mispredicted branch. Four of the most frequently mispredicted branches,
in three places, test data that is close to a coin flip, so they are now
computed without a branch. Output is byte-identical: record md5 (non-`@PG`)
matched the previous `main` on 5M-pair WGS and WES slices (150 bp / 76 bp paired,
hg38), also under both `--compat` targets, at the AVX-512BW tier (x86-64) and on
AWS Graviton 4 (arm64, NEON tier). The AVX2 tier was checked on the WGS slice
(default mode) and also matched.

- **Chaining index step.** The flat chaining index's binary-search step is
  written as a select, but clang's conditional-move conversion had turned it back
  into a branch, which mispredicted about 37% of the time in that profile. It is
  marked unpredictable, so it stays a conditional move.
- **Ungapped fast path (two branches).** The run-length walk updates its record
  with conditional moves instead of guarding each run, and the scalar tail of
  `ungapped_analyze` (the bases past the last 16-wide block) counted mismatches
  and tested for ambiguous bases arithmetically, deciding once. ([#851](https://github.com/fg-labs/bwa-mem3/pull/851)
  has since replaced that tail: the scan, `ungapped_scan`, is vector code
  on every tier, takes the bases past the last block as one more 16-byte step
  (the 16 bytes ending at the query end, or two overlapping loads below 16
  bases), and ORs every loaded block into one ambiguity test decided after the
  last block.)
- **Seeding lookahead prefetch.** The lockstep SMEM driver's cross-slot
  prefetch, a pure hint, always issues two prefetches with the address chosen by
  mask selects, instead of branching on the lookahead slot's phase. It now warms
  only the two blocks the slot reads next (the forward interval's `l` / `l + s`,
  or the first backward interval's `k` / `k + s`) rather than all four blocks of
  the forward interval or both blocks of every backward interval. (Both lockstep
  seeding drivers have since dropped this cross-slot prefetch in
  [PR #676](https://github.com/fg-labs/bwa-mem3/pull/676): each slot's own
  end-of-step prefetch already covers what it reads next. Dropping it measured
  −2.13% wall on Sapphire Rapids (AVX-512BW), −1.11% on Zen 3 (AVX2) and −1.53%
  on Graviton 4 (NEON), whole aligner at `-t 16` on a 5M-pair WGS slice, clang
  19.1.7, so the figures below include a prefetch that is now gone.)

Whole-aligner wall at `-t 16`, clang 19.1.7, against the previous `main`, mean
paired difference of 4-8 interleaved reps per arm ± its standard error: AMD
Zen 5 (x86-64, AVX-512BW tier) −2.5 ± 0.4% WGS and −4.1 ± 0.5% WES; the same host
at the AVX2 tier −1.6 ± 0.3% WGS; AWS Graviton 4 (arm64, NEON tier) −0.3 ± 0.1%
WGS and −0.35 ± 0.13% WES.

## Lockstep flush and unique-result sorts ([PR #586](https://github.com/fg-labs/bwa-mem3/pull/586))

Two byte-identical changes on top of [PR #584](#hot-data-dependent-branches-pr-584):

- **Lockstep flush.** Both lockstep seeding drivers (SMEM and the bwtSeed
  strategy) emit finished reads in input order. They found the slot holding the
  next read to emit by scanning every slot until none made progress. Input `i`
  always lives in slot `i mod N` (slot `s` is seeded with input `s`, and the slot
  freed by input `k` is refilled with input `k + N`), so that slot is now a
  counter that wraps at the lockstep width `N`. The emit order and slot reuse are
  unchanged. (The SMEM driver has since dropped this pass: see
  [Lockstep SMEM slot refill](#lockstep-smem-slot-refill-pr-626).)
- **Branchless partition for unique-result sorts.** Five sort functions use
  pdqsort's branchless (block) partition, which permutes equal elements
  differently from the default one: the mate-pair key sort (used for both the
  candidate and the proper-pair keys, which are asserted pairwise distinct), and
  the two dedup pair sorts and two hash sorts, each of which already keeps its
  result only when it has no tie and otherwise re-sorts with the klib introsort.
  So the sorted output cannot depend on the partition.

Output was verified identical (record md5, non-`@PG`) to the previous commit on the
5M-pair WGS and WES slices, also under both `--compat` targets, on AMD Zen 5
(x86-64) at the AVX-512BW tier, and on AWS Graviton 4 (arm64, NEON tier; WGS also
under both `--compat` targets, WES default). On the WGS slice on AMD Zen 5
(x86-64) it also matched at the AVX-512BW tier with the flat chaining index off
(`BWA3_CHAIN_FLAT_CAP=0`) and at SMEM and BWT-seed lockstep widths 3 and 64, and
at the forced AVX2 tier with default settings. Whole-aligner wall at `-t 16`, clang 19.1.7, mean
paired difference of interleaved reps ± its standard error, against PR #584:

| host | tier | WGS | WES |
|---|---|---:|---:|
| AMD Zen 5 (x86-64, 16 pinned cores) | AVX-512BW | −1.10 ± 0.18% (26 reps) | −2.03 ± 0.41% (12 reps) |
| AWS Graviton 4 (arm64) | NEON | −0.60 ± 0.03% (10 reps) | −0.92 ± 0.07% (8 reps) |

An earlier revision that found the flush slot through an input -> slot table
instead of the counter measured, all on the WGS slice: −1.48 ± 0.25% on AMD Zen 5
(x86-64, AVX-512BW tier), within noise of the counter; −0.68 ± 0.25% on the same
host at the forced AVX2 tier; and, measured separately, −0.58 ± 0.25% (Zen 5,
AVX-512BW) and −0.43 ± 0.06% (AWS Graviton 4, arm64, NEON tier) for the SMEM-driver
flush change, and −0.48% (Zen 5, AVX-512BW) and −0.10% (Graviton 4, NEON) for the
sorts.

## Lockstep SMEM slot refill ([PR #626](https://github.com/fg-labs/bwa-mem3/pull/626))

The SMEM lockstep driver refilled a slot only when its read was emitted, and reads
are emitted in input order, so a read that finished behind a slower, earlier read
held its slot idle until that read was out. Counted with an instrumented build on
the first 200k pairs of a 1M-pair WGS slice (HG002, hg38) at `-t 1`, on an Apple M2
Max (arm64, NEON, Apple clang 21.0.0), 28.8% of the driver's slot visits (40.0M of
138.7M) were such idle visits; an early version of this change, with a window of 4
reads per slot, cut slot visits by 28% with the same forward and backward steps. The
driver now retires a finished read and refills its slot in the same stepping pass. A
per-thread parked list (`src/smem_parked.h`) holds the matches of reads that finish
early and emits every read in input order, so `matchArray` is written exactly as
before; only which reads share a stepping pass changes, and a read's walk depends on
nothing but its own slot. Reads may start at most 8 reads per slot, rounded up to a
power of two, ahead of the oldest unemitted one, which bounds how many reads are
parked; the window lets the parked list be a fixed-size ring and caps how far one
slow read lets the others run ahead. The re-seeding (bwtSeed) lockstep driver is
unchanged: it has almost no such idle visits.

Output was identical (record md5, non-`@PG`) to the code before this change on a 5M-pair
WGS slice (HG00096, hg38) at `-t 16` and on its first 200k pairs at `-t 1` and
under `--compat=bwa-mem2`, on AWS Graviton 4 (c8g.4xlarge, arm64, NEON tier) and
AMD Zen 4 (c7a.4xlarge, x86-64, AVX-512BW tier), with windows of 2, 4 and 8 reads
per slot. clang 19.1.7, 5 rotated rounds, median of the per-round change against
the code before this change:

| host | run | SMEM stage | user CPU |
|---|---|---:|---:|
| AWS Graviton 4 (arm64, NEON) | 5M pairs `-t 16` | −1.2% (5/5 faster) | −0.42% |
| AWS Graviton 4 (arm64, NEON) | 200k pairs `-t 1` | −1.0% (5/5 faster) | −0.15% |
| AMD Zen 4 (x86-64, AVX-512BW) | 5M pairs `-t 16` | −3.0% (5/5 faster) | −0.71% |
| AMD Zen 4 (x86-64, AVX-512BW) | 200k pairs `-t 1` | −2.5% (4/5 faster) | −0.27% |

On Graviton 4 at `-t 16` the user CPU before this change varied by 0.07% across
rounds, and every round of this one was 0.3-0.5% lower. A window of 4 reads per
slot measured the same as 8 on Graviton 4 and less on Zen 4 (SMEM stage −1.6% / −1.8%);
2 reads per slot measured less on both.

## Seed jump table ([PR #672](https://github.com/fg-labs/bwa-mem3/pull/672))

Every SMEM forward walk, in the first pass and in the second-pass re-seeding
(`min_intv = s + 1`), and every third-pass re-seeding (bwtSeed) walk starts from
a 1-base interval and extends it one base at a time, so the first steps of all
walks repeat the intervals of the same few short strings. At index load,
bwa-mem3 now builds a table of the interval of every string of 1 to D bases,
where D is the table depth (by default set by the index's size, see below),
each computed exactly as the walk's own forward step computes it, and a walk
takes its first steps from the table instead of the FM index: an SMEM walk up
to the read end, the first `N` or depth D, and a bwtSeed walk straight to length
`min(D, minSeedLen - 1)`, where it cannot yet stop. Only the lockstep drivers read the table; a build with
lockstep disabled (`SMEM_LOCKSTEP_N` or `BWTSEED_LOCKSTEP_N` set to 1 or less)
still builds it but steps that pass's walks from the FM index, as before. The
walks reach the same intervals and take the same exits, so
output is expected to be byte-identical. It was measured byte-identical on the
HG00096 slice on the three hosts and SIMD tiers in the table below (with the
table's original 24-byte entries, see below), and the unit tests check interval
parity on the phiX fixture.

The default depth ([PR #844](https://github.com/fg-labs/bwa-mem3/pull/844)) is
the largest D up to 12 whose deepest level has at least
8 BWT rows per string (8 × 4^D ≤ the BWT length, both strands), and at least 2
(a BWT shorter than 128 rows still gets depth 2): a deeper level,
four times the table, would hold mostly strings the reference does not contain.
That is 12 on hg38 (99.8% of its 12-base strings occur), 11 on chr21 (92% of the
11-base strings; 70% at 12), 10 on E. coli K-12 (93%; 70% at 11) and 5 on phiX
(99%; 84% at 6). The table holds (4^(D+1) − 4) / 3 entries of 16 bytes: 358 MB
at 12, 89.5 MB at 11, 22.4 MB at 10, 22 KB at 5. Each process builds its own
table, with the index-load threads, unless its index is staged in shared memory
(`bwa-mem3 shm`): the segment carries the table, built at staging, and an
attached run reads that copy in place when it can tell that the segment is on
huge pages; on a segment on 4 KB pages, or one whose page backing it cannot
determine, it copies the table into private memory advised for huge pages (358 MB
per process at depth 12) instead of building one (see
[`shm`](../cli/shm.md#no-flags-idxbase--stage-an-index)). Either way the table must be
filled, compatible (the entry layout this release reads, for the same reference
length) and at least as deep as the run wants: a run attached to a segment staged
without the table, or whose table is unfilled, in another entry layout (as an older
release's), for another reference length, or shallower than it wants, builds a
private table, on huge pages too. An entry packs the
interval's k, l and s, each below 2^40, into two 64-bit words; it first held
them as three 64-bit integers (24 bytes, 33.6 MB at depth 10), the entries the
first measurements below ran with.

Measured with the 24-byte entries, before the 16-byte packing, the
word-at-a-time lookup code and the aarch64 next-read hint at a lockstep slot
refill (this paragraph, the table and the next one): whole-aligner `mem -t 16` on a 5M-pair WGS slice (HG00096, 2x150, hg38), clang
19.1.7, index in shared memory (so every run includes the table build), median
of the paired per-rep difference against the same build without the table over
6 interleaved reps, with its bootstrap 95% CI. Output was byte-identical on every run
on each of these hosts.

| host | tier | wall | CPU (user) |
|---|---|---:|---:|
| AWS c7i.4xlarge (Sapphire Rapids, x86-64) | AVX-512BW | −1.84% [−1.88, −1.70] | −1.80% [−1.97, −1.74] |
| AWS c6a.4xlarge (Zen 3, x86-64) | AVX2 | −2.77% [−3.97, −1.48] | −2.72% [−4.00, −1.47] |
| AWS c8g.4xlarge (Graviton 4, arm64) | NEON | −1.60% [−2.91, −1.24] | −1.80% [−3.05, −1.37] |

On the first 200k pairs of the same slice, with the index loaded from the page
cache on every run (so the load and the table build are a larger share of the
wall), 12 reps gave −0.61% to −0.71% wall on the three hosts. On those runs
peak RSS rose by 26 MB to 44 MB (paired median), in line with the table's size then
(33.6 MB).

The 16-byte entries ([PR #843](https://github.com/fg-labs/bwa-mem3/pull/843))
against the 24-byte ones, same-host A/B, clang 19.1.7,
`mem -t 16` on the 5M-pair hg38 WGS slice, default depth (10), mean and standard
error of the paired per-rep CPU (user + sys) difference: AMD Zen 4 (AVX-512BW,
12 reps) +0.20 ± 0.17% paired-end and +0.52 ± 0.26% single-end (3 and 5 of 12
reps lower, not resolved from zero), AMD Zen 3 (AVX2, 10 reps) −0.01 ± 0.08%
single-end. On Zen 4 the field decode adds 0.14% (paired) and 0.26% (single-end)
user-space instructions. Wall tracked CPU, peak RSS moved by under 0.04 GB in
either direction, and output was byte-identical on every run. The packing is a
memory change: it saves 11.2 MB per process at depth 10 and 179 MB at
depth 12. Intel Sapphire Rapids and Graviton4 ran it only together with the
neighboring seeding changes, which were faster as a group on all four hosts.

The size-capped default ([PR #844](https://github.com/fg-labs/bwa-mem3/pull/844))
(12 on hg38, 11 on chr21, 10 on E. coli) against the
previous default 10, same-host A/B, clang 19.1.7, paired per-rep median CPU (user
+ sys) of `mem -t 16` on the hg38 WGS slice (5M pairs paired-end / single-end,
then its first 1M pairs), with chr21 real pairs at `-t 8` on the chr21 index:

| host | tier | 5M PE | 5M SE | 1M PE | chr21 PE | peak RSS (5M PE) |
|---|---|---:|---:|---:|---:|---:|
| AMD Zen 4 | AVX-512BW | −0.08% | −0.90% | −0.52% | −0.30% | +2.3% |
| AMD Zen 3 | AVX2 | −0.28% | −1.04% | −0.53% | −0.94% | +2.0% |
| Intel Sapphire Rapids | AVX-512BW | −0.57% | −0.80% | −0.40% | −0.70% | +2.0% |
| Graviton4 | NEON | −0.52% | −0.73% | −0.33% | −1.18% | +3.0% |

12 reps on Zen 4, 6 elsewhere; output was byte-identical on every run. On
`--compact-occ` the same change measured −0.53% to −1.15% CPU paired-end and
−0.65% to −1.00% single-end on the four hosts. Each process holds its own table,
so the cost is per process: about +0.3 GB peak RSS on hg38 (13.2 to 13.5 GB) and
+0.1 GB on chr21, and four concurrent processes on one index attached from
shared memory used 1.2–1.4 GB more memory in total (Zen 4, Graviton4). On
E. coli the rule gives 10, the previous default, so nothing changes there; on
phiX it gives 5, so the default table shrinks from 22.4 MB to 22 KB.

| Variable | Effect |
|---|---|
| `BWA3_BWTSEED_JUMP=<n>` | Table depth, for all three seeding passes (the first- and second-pass SMEM walks and the third-pass bwtSeed walks): `0` builds no table (every walk steps from its first base; set for `mem`, it also leaves a table staged in a `bwa-mem3 shm` segment unused, and set for `shm`, it stages none), `2`–`12` sets the depth (1.4 MB at 8, 22.4 MB at 10, 89.5 MB at 11, 358 MB at 12). An unset or empty value (`BWA3_BWTSEED_JUMP=`) silently keeps the default, which depends on the index's size (above: 12 on hg38); any explicit depth replaces it; any other value is reported to stderr and the default used. The depth cannot change output by design: the table only replaces a walk's first steps with a lookup of the interval those same steps reach (each entry is built with the walk's own forward step), so the walk resumes from the same interval and takes the same exits. Whole-aligner output was measured byte-identical between depth 10 (the default then) and no table (the 5M-pair hg38 WGS runs above on Sapphire Rapids AVX-512BW, Zen 3 AVX2 and Graviton4 NEON, 24-byte entries), and between the size-dependent default and depth 10 (the hg38 5M/1M and chr21 runs above on Zen 4 and Sapphire Rapids AVX-512BW, Zen 3 AVX2 and Graviton4 NEON). At every accepted value (`0` and each of `2`–`12`), `test/run_unit_tests.sh` runs the two lockstep parity tests (`smem_lockstep_parity_test`, `bwtseed_lockstep_parity_test`) on the checked-in reference fixture and requires every case, each comparing the table-reading lockstep driver with the scalar driver field by field, to pass with the same per-case seed and SMEM counts as at the default depth; `seed_jump_table_test` checks every table entry against the stepped walk at depths 2–5 and 12. CI runs that harness on Linux x86-64 (AVX2 build), Linux arm64 and macOS arm64 (NEON). |

## Unique-match text compare under `--meth` ([PR #842](https://github.com/fg-labs/bwa-mem3/pull/842))

When an SMEM forward walk is left with a single match (an interval of size 1),
the lockstep driver finds the match's text position and compares the rest of the
read with the reference text directly, instead of stepping the FM index one base
at a time. That compare reads the index's packed reference (pac). `--meth`
seeds against the converted seed index (`<prefix>.meth.*`) but does not load
the seed pac (about 1.6 GB on hg38), so until now every `--meth` walk stepped
the FM index to its end.

`--meth` now reads the seed text through the original reference's pac, which it
loads for extension anyway: seed contig 2i (`r`) is original contig i with every
G as A, and contig 2i + 1 (`f`) the same contig with every C as T, at the same
offsets. A compare uses a 4-bases-per-byte table with the conversion applied,
and on the reverse-complement half the complement in reverse order. The seed
index's ambiguous runs (N and other IUPAC codes) hold random bases that differ
from the original pac's, so a compare that reaches one goes back to stepping the
FM index from where the walk left off. The added memory is a table of the seed
text's segments (one per contig copy, split at its ambiguous runs; on hg38's
3,366 contigs and 1,186 ambiguous runs, at most about 11,500 segments of 17
bytes, under 0.4 MB with the vectors' spare capacity). The walks end where they
ended before and keep the same matches, so output is expected to be
byte-identical.

This needs the original reference and the seed index to describe the same
sequence, as `index --meth` builds them from one FASTA. At load, the contigs
(names, lengths, offsets) and the ambiguous runs of the two must line up: the
seed index's runs, mapped back onto each original contig from both copies, must
cover exactly the positions of the original's. Otherwise the compare stays off
and `mem` says why at the default verbosity
(`[W::main_mem] --meth seed text compare off: …`), with the same output. This
catches an original rebuilt with its N runs moved, and, in an index built before
[#1005](correctness.md#fasta-whitespace), a contig that starts with a NUL byte,
which that index's `.amb` does not record as an ambiguous base; it does not
detect base edits outside the ambiguous runs.

Measured with `mem --meth -t 16` on a 5M-pair EM-seq slice against the hg38
`--meth` index, same-host A/B, clang 19.1.7, paired per-rep median CPU (user +
sys) of the compare on against the same binary with `BWA3_METH_S1_TEXT=0`
(paired-end / single-end): AMD Zen 4 (AVX-512BW, 12 reps) −0.60% / −2.08%,
AMD Zen 3 (AVX2) −1.29% / −2.25%, Intel Sapphire Rapids (AVX-512BW) −1.03% /
−1.75%, Graviton4 (NEON) −0.68% / −1.56% (6 reps each). Peak RSS was
unchanged, and output was byte-identical on every run. Loading the seed index's
own pac (about 1.6 GB) and running the existing compare on it costs the same CPU
but 1.4–1.8 GB more peak RSS on every host.

Without `--meth` the walk's code is unchanged: the `--meth` path runs its own
instantiation of the lockstep driver, and the plain path only gains a check,
once per driver call, of whether that table is set.

| Variable | Effect |
|---|---|
| `BWA3_METH_S1_TEXT=0\|1` | Under `--meth`, `1` (default) lets the unique-match text compare read the seed text through the original reference's pac; `0` steps every walk through the FM index, as before. An unset or empty value keeps the default silently; any other value is reported (`[W::bwa-mem3] ignoring BWA3_METH_S1_TEXT=… (expected 0 or 1)`) and the default applies. It only chooses between exact paths, so output is the same either way by design; `test/regression/meth_s1_text_identity.sh` compares the two byte for byte (also with a stale original, where the compare must turn itself off), and `test/unit/test_meth_s1_text.cpp` checks that the `--meth` compare's SMEMs and bwtSeed first-walk records equal the stepped walk's and, SA tags included, those of the compare on the seed index's own pac, and that mismatched pairs are refused. Without `--meth` it has no effect. |

## Thread idle tail ([PR #590](https://github.com/fg-labs/bwa-mem3/pull/590))

A timeline trace of each `kt_for` pass and pipeline step, on top of
[PR #586](#lockstep-flush-and-unique-result-sorts-pr-586), on a 5M-pair WGS slice
(hg38) at `-t 16 -K 160000000`, clang 19.1.7, showed the 16-thread pool idle for
2.2% of wall on AWS Graviton 4 (m8g.4xlarge, arm64, NEON tier) and 3.2% on AMD
Zen 5 (m8a.4xlarge, x86-64, AVX-512BW tier), 16 cores each without SMT. Most of it
was not load imbalance but serial work on the thread that drives the pool: the
read-dedup pre-pass (~25 ms per chunk on both hosts) and the insert-size
estimate's candidate count (~16 ms per chunk on Graviton 4, ~30 ms on Zen 5) both
ran while every worker waited. The rest was the
end-of-pass barrier, where workers finishing early wait for the last full-size
work item. Three byte-identical changes:

- **Read-dedup pre-pass on the read step.** The pre-pass that finds duplicate read
  pairs now runs on the pipeline's read step, overlapping the previous chunk's
  alignment, instead of in front of this chunk's alignment. It does so for every
  chunk the pre-pass applies to (paired-end input with `--dedup-reads`
  not off) that is read in one piece; the first chunk of a run, read in slices, is
  not memoized. It is a pure function of the chunk's read bases and their order, so
  the result is the same. Smart-pairing input still runs it on the alignment step,
  as before.
- **Parallel insert-size count.** The candidate loop of the insert-size estimate
  runs as one more `kt_for` pass: each worker counts its pairs into its own
  histogram and the histograms are summed. The counts are integers, so the sum is
  exact whatever the split, and the percentile / mean / std.dev step that follows
  is unchanged.
- **Smaller final work items.** About the last `n_threads × BATCH_SIZE` reads of
  each `kt_for` pass (rounded to whole batches) are cut into quarter-size items,
  so the workers reach the barrier closer together. This makes the item
  boundaries, and so which reads share a SIMD lane group, depend on `-t`; before
  it they depended only on the batch (`-K`). By construction output does not
  change (it was measured identical only on the workloads, hosts and tiers listed
  below), because items stay whole read pairs, every pass writes per-read results, and the
  batched kernels return each pair's result whatever it is grouped with: the
  banded extension since [PR #565](correctness.md#banded-sw-extension-results-depended-on-their-simd-lane-group-pr-565),
  and the `kswv` mate-rescue kernels, which score every pair exactly (as the scalar
  `ksw_align2` does, field for field, at every gap open, `-O x,0` included since
  [#886](https://github.com/fg-labs/bwa-mem3/pull/886)).
  `test/regression/thread_determinism.sh` compares `-t 1`,
  `-t 3` and `-t 4` at a fixed `-K`.

Output was verified identical (record md5, non-`@PG`, and record count) to the
previous `main` on 5M-pair WGS and WES slices (150 bp / 76 bp paired, hg38), also
under both `--compat` targets and with `BWAMEM3_DEDUP_READS=on`, on AWS Graviton 4
(arm64, NEON tier) and AMD Zen 5 (x86-64, AVX-512BW tier). `--dedup-reads` applies
to every batch of those runs but the first, which is read in slices and not
memoized; `thread_determinism.sh` and `dedup_reads_byte_identity.sh` also compare
it on and off over several batches with duplicated pairs. Unsorted output at
`-t 1`, `-t 7` and `-t 16` (same `-K`) was identical on the WES slice, default and
`--compat=bwa-mem`, on both hosts. Whole-aligner wall at `-t 16`, clang 19.1.7,
mean paired difference of interleaved reps ± its standard error, against PR #586:

| host | tier | WGS | WES |
|---|---|---:|---:|
| AWS Graviton 4 (arm64) | NEON | −1.25 ± 0.02% (10 reps) | −1.93 ± 0.10% (8 reps) |
| AMD Zen 5 (x86-64, 16 pinned cores) | AVX-512BW | −2.46 ± 0.35% (14 reps) | −3.37 ± 0.44% (12 reps) |

Per-chunk CPU time was unchanged within ±0.5%, so the gain is idle time removed
rather than less work. With the WES mates fed through single-threaded `gzip -dc`
pipes, so that reading is slower, Graviton 4 still gained −1.26 ± 0.19% (6 reps).
The Zen 5 timings were taken before PR #588 raised the Zen 5 lockstep widths to
32/32, so both arms ran the 16/24 widths. This change does not touch seeding, and
output identity was re-checked after #588, but the Zen 5 gain was not re-measured
at 32/32.

## First input slice read after the index load on x86-64

With the default reader and local or stdin inputs, `mem` opens its inputs and
reads the first slice on a helper thread while the index loads (see
[`mem` → Read inputs](../cli/mem.md#read-inputs)). The load runs its parallel
phases on up to 8 workers, and each phase ends with its slowest worker. On an
x86-64 host that caps the load at 8 workers the helper is a ninth busy thread
during the first phase at `-t 8` and above: one worker then shares a core, and
the phase ends 25–100 ms later, more than the 15–20 ms read saves. There the helper still opens the inputs
during the load, so an input that cannot be opened is still found early, but
reads the slice only once the load is over, while the pipeline is set up. On
AMD Zen 3, whose load is capped at 4 workers, and on arm64 the extra thread
costs the load nothing and the read stays during the load. The slice is the
same either way, so output is byte-identical; the `-v 4` line
`first slice read after the index load` (or `during`) says which ran.

Measured on hg38 with plain FASTQ runs of 50k, 200k and 1M read pairs (`-t 16`,
clang 19, 12 interleaved runs), together with the other input-path changes made
with it, against the build before all of them: wall time fell 15 / 22 / 26 ms
on Sapphire Rapids, where reading during the load instead added 25–33 ms, and
11 / 17 / 50 ms on Zen 4 (both x86-64, AVX-512BW tier). The same build with
`BWA_MEM3_PREREAD_HOLD=0` isolates the hold: holding was 49 / 35 / 53 ms faster
than reading during the load on Sapphire Rapids and 27 / 30 / 48 ms faster on
Zen 4. On Zen 3 (x86-64, AVX2 tier) and Graviton 4 (arm64, NEON tier) holding
the read cost 27–73 ms on 5M-pair BGZF runs, so the read stays during the load
there.

The read is also held, on every host, when the index is staged in shared memory
(`bwa-mem3 shm`, which `mem` then attaches). The attach takes next to no time, so
reading "during the load" overlaps nothing, and the helper instead competes with
the pipeline's threads as they start. Before it starts the helper, `mem` checks
that the index has a complete stage in shared memory (a stage still running or
interrupted does not count); the `-v 4` line then reads
`first slice read after the index load (held: index staged in shared memory)`.
Measured on AMD Zen 3 (c6a.16xlarge, x86-64, AVX2 tier) with a 5M-pair hg38 WGS
slice as plain gzip paired-end FASTQ at `-t 64` (clang 19), the index attached
from shared memory: reading during the load was +2.5 ± 1.0% wall time against
the build before the input-path changes (8 interleaved rounds), and holding the
read was −0.6% (median of 10 runs). With the index loaded from disk (warm page
cache) at `-t 64`, and attached from shared memory at `-t 16`, holding the read
changed wall time by less than the run-to-run spread (−0.4% and −0.3%).

| Variable | Effect |
|---|---|
| `BWA_MEM3_PREREAD_HOLD=0\|1` | `1` makes the first-slice read-ahead read once the index load is over (the inputs are still opened during the load); `0` reads during the load. The default is `1` when the index is staged in shared memory (any host) and on an x86-64 host whose index load is capped at 8 workers (all but AMD Zen 3), and `0` otherwise (AMD Zen 3 and arm64 with a disk load). Any other non-empty value is reported on stderr (`WARNING: BWA_MEM3_PREREAD_HOLD='…' is not 0 or 1; ignoring it and using N`) and the default applies. The default keys on the host's cap, not on the workers a run's `-t` or `BWA3_LOAD_THREADS` leaves the load (measured at `-t 16`, where the two agree). Not read when the read-ahead does not run (`--legacy-reader`, `--profile`, `--huge-pages`, a `<cmd` or URL input). Output is the same either way; `test/regression/input_error_reporting.sh` checks the `-v 4` line for the mode, and `test/shm_round_trip_test.sh` checks it with a staged index. |

## SAM output buffer

Output streaming writes each finished work item's SAM text from one thread, one
write per record into the output `FILE`'s buffer. Through the C library's
default buffer (4 KiB for a file or pipe) that is a `write(2)` per 4 KiB, and as
the SAM pass got faster the streamer fell behind it: records it had not written
by the end of the pass stayed in memory until the batch's write step, which set
peak RSS on short runs. The SAM output (stdout or `-o`) now gets a 1 MiB buffer
before the header is written. The same bytes go out in the same order, so output
is byte-identical; only the size of each `write(2)` changes. A terminal keeps
the writer's existing buffering: the C library's line buffering for plain SAM,
and htslib's buffer, which is not flushed at each newline, for `--meth` SAM.

Measured on a 2×150 bp chr21 paired-end sample at `-t 8` (5 interleaved reps,
clang 19, each host's default SIMD tier): CPU time 0.3–2.7% lower on AWS
Graviton 4 (NEON), AMD Zen 3 (AVX2), AMD Zen 4 and Intel Sapphire Rapids
(AVX-512BW) (about 1.2 s less system time on x86), peak RSS 0.07 GB
lower on Zen 4 and 0.11 GB on Zen 3, flat elsewhere. On a 5M-read WGS slice
(HG00096, hg38) at `-t 16` (3 reps, same compiler and tiers), CPU / wall time
paired-end: −1.2% / −1.5% on Zen 4, −1.4% / −1.2% on Zen 3, −0.0% / −0.2% on
Sapphire Rapids and −0.0% / −0.3% on Graviton 4; single-end: within ±0.1% CPU and
−0.1% to −0.6% wall on all four; peak RSS within the per-rep spread (at most
+0.07 GB on a 13 GB peak).

| Variable | Effect |
|---|---|
| `BWA_MEM3_OUT_BUFFER=<bytes>` | Size of the SAM text output buffer (also the `--meth` SAM writer's; a BAM container keeps its own): `0` keeps the C library's (under `--meth`, htslib's) buffer, otherwise 4096 to 268435456 bytes (default 1048576). Any other value is reported on stderr and the default kept. Output is the same at any size; `test/regression/mem_io_cli.sh` and, under `--meth`, `test/regression/meth_sam_output.sh` check this and the warning. |

## `--meth` SAM text formatted on the workers

`--meth` builds its records as `bam1_t`, and without `--bam` htslib turns each
one into SAM text as the write step writes it, one record at a time on that one
thread. With this change the process step formats each batch's records on its
worker pool instead, one read pair (or single read) at a time: QC-fail
propagation across the pair, then each record's text in record order, held at
its exact size until the write step writes it. The write step then only copies
bytes. The records, their text and their order are the same, so output is
byte-identical.

It is on by default on arm64 and off by default on x86. On Graviton 4 the
write step's formatting held the pipeline back. On x86 the write step keeps up
at 16 threads, so formatting on the workers moved no wall time and cost CPU.
Measured with `mem --meth --meth-scoring genomic -t 16`, SAM to a file on an EBS
volume, clang 19.1.7, as the median of paired per-rep differences over 6–8
interleaved reps against the build without the change. Sets were 2M simulated
directional EM-seq-like pairs on chr21 and a 5M-pair EM-seq sample on hg38
(`-K 100000000`). Output was byte-identical on every run.

| host | chr21 wall / CPU / peak RSS | hg38 EM-seq wall / CPU / peak RSS |
|---|---|---|
| AWS m8g.4xlarge (Graviton 4, arm64), on | −2.5% / +0.5% / +0.2% | −2.1% / +0.4% / −1.8% |
| AWS m7a.4xlarge (Zen 4, x86-64), if forced on | 0.0% / +1.1% / −0.9% | −0.4% / +1.4% / −0.5% |
| AWS m7i.4xlarge (Sapphire Rapids, x86-64), if forced on | −0.4% / +0.5% / −1.1% | 0.0% / +0.5% / −0.5% |

| Variable | Effect |
|---|---|
| `BWA_MEM3_METH_PREFORMAT=0\|1` | Under `--meth` with SAM text output, `1` formats the records on the process step's worker pool and `0` formats them in the write step, as before. The default is `1` on arm64 and `0` on x86. Any other value is reported on stderr (`WARNING: BWA_MEM3_METH_PREFORMAT='…' is not 0 or 1; ignoring it and keeping the default (…)`) and the default kept. At the default verbosity the run logs which path it took (`--meth record formatting: worker pool` or `write step`): `1` needs SAM text without compression. BAM output (`--bam`) and runs without `--meth` are unaffected. Output is the same either way; `test/regression/meth_sam_output.sh` compares the two byte for byte, single- and multi-threaded, single- and paired-end. |

## Reads held two bits a base

`mem` keeps more than one batch of reads in memory at once: the batch being
aligned, the one the reader has ready, and, while it is written, the one before.
Each read's bases take one byte a base for that whole time. With
`BWA3_READS_2BIT=1` the reader stores a read whose bases are all uppercase `A`, `C`, `G` or `T` at two bits a
base, a quarter of the bytes. Any other read (one with an `N`, an IUPAC code, a
lowercase base, a `-` or a control byte) keeps the bytes it was read with. Just
before a batch is aligned, its packed reads are unpacked in parallel back to the
exact ASCII the reader saw, and that copy is freed once the batch's records are
built. The batch waiting to be aligned and the one being written therefore hold
a quarter of a byte a base for their packed reads, while the batch being aligned
holds a quarter more than before. Every consumer of a read's bases sees the
same bytes as before, so output is byte-identical by construction. The two
read-step consumers that run before the unpack handle the packed form exactly:
the `--meth` C→T / G→A projection, and the `--dedup-reads` pre-pass, which
groups the same pairs because packing is a bijection on those four bytes.
`--legacy-reader` never packs. `test/regression/reads_2bit_identity.sh`
compares `BWA3_READS_2BIT=1` with `BWA3_READS_2BIT=0` on N-rich reads in every
mode.

It is off by default on every architecture. Measured with
`BWA3_READS_2BIT=1` against `=0` on the same binary (hg38 5M paired-end and
single-end at 16 threads, chr21 real and simulated reads at 8 threads; Graviton
4 (arm64, NEON tier), Zen 3 (x86-64, AVX2 tier), Zen 4 (x86-64, AVX-512BW tier
and forced AVX2), Sapphire Rapids (x86-64, AVX-512BW tier); clang 19), peak RSS was
0.04–0.21 GB lower on every host and workload, the most on chr21 real reads
(0.12–0.21 GB of 1.7–1.9 GB). On the x86 hosts CPU time rose 0.1–1.2%, the
most on chr21 real reads. On Graviton 4 a later same-host A/B (hg38 5M
paired-end and single-end and 1M paired-end at 16 threads, 6 interleaved reps,
clang 19.1.7) put the cost at 0.1–0.2% CPU time for 0.3–0.7% lower peak RSS, so
it is off there too.

| Variable | Effect |
|---|---|
| `BWA3_READS_2BIT=0\|1` | `1` holds a read of only uppercase `A`/`C`/`G`/`T` two bits a base until its batch is aligned; `0` holds every read's bases as the ASCII it was read with, one byte a base, as before. The default is `0` on every architecture. Any other value is reported (`[W::bwa-mem3] ignoring BWA3_READS_2BIT=… (expected 0 or 1)`) and the default applies. The variable is read only by the default reader: under `--legacy-reader`, which never packs, it is ignored and not checked. `1` lowers peak RSS by 0.04–0.21 GB for 0.1–1.2% more CPU time on x86 (AVX2 and AVX-512BW tiers) and 0.1–0.2% more on Graviton 4 (NEON tier). Output is the same either way by design; `test/regression/reads_2bit_identity.sh` compares the two byte for byte and checks the default and the warning. |

## One batch of read-ahead for paired-end input

`mem` runs three pipeline threads when it has more than two worker threads:
they take turns reading a batch, aligning it and writing it. With all three
busy, one batch was being aligned, a second had been read and was waiting for
the align step, and a third was being read behind it, so three batches of reads
were in memory. For paired-end input the third buys nothing: a batch takes
several times longer to align than to read, and the second is already waiting.
The reader now starts the next paired-end batch only once the waiting batch
has entered the align step, which still overlaps every read with a batch's
compute and keeps one batch of reads fewer in memory. Single-end input keeps
the second batch of read-ahead: a single-end batch aligns in about the time it
takes to read one from compressed input, and the extra batch absorbs the
reader's variation. The same reads go through the same steps in the same order,
so output is unchanged; `test/regression/thread_determinism.sh` compares the
two settings for both kinds of input.

Measured against the previous read-ahead at 16 threads on hg38 with 5M
paired-end reads (`-K 100000000`, clang 19): peak RSS 0.14 GB lower on
Graviton 4 (arm64, NEON tier) and 0.20 GB lower on Zen 4 (x86-64, AVX-512BW
tier), CPU and wall time unchanged within noise. With the bound applied to
single-end input as well, single-end wall time rose 1.3% on Graviton 4, which is
why it is not. Far above 16 threads the bound costs some wall time: on a 96-core
Graviton 4 (arm64, NEON tier; the same paired-end reads as
BGZF, decoded on one thread), `BWA_MEM3_READ_AHEAD=2` ran 0.8% faster at
`-t 64` and 0.6% faster at `-t 96` for 0.02–0.05 GB more peak RSS, and was
neutral at `-t 32`.

| Variable | Effect |
|---|---|
| `BWA_MEM3_READ_AHEAD=1\|2` | Batches the reader may run ahead of the align step: `1` reads one batch ahead, `2` lets a second batch be read behind it. The default is `1` for paired-end input and `2` for single-end. Digits only (`01` is `1`); any other non-empty value is reported on stderr (`WARNING: BWA_MEM3_READ_AHEAD='…' is not 1 or 2; ignoring it and using N`, N the default) and the default kept. Output is the same either way. |

## BGZF input decoded on several threads

A BGZF file (what `bgzip` writes) is a run of independent deflate blocks of at
most 64 KB each. The reader used to inflate them one at a time on its own
thread, which stopped keeping up above about 32 threads: on a 96-core Graviton
4 (arm64, NEON tier; hg38, 5M reads, `-K 100000000`), the same reads given as plain text ran 30%
faster single-end and 7.3% faster paired-end at `-t 96` (14% and 2.9% at
`-t 64`). Above `-t 16`, the reader now hands blocks to worker threads, which
inflate them and check their CRCs, while it parses the block headers and takes
the inflated blocks back in file order. When it is ahead of the workers, it
inflates the next queued block itself instead of waiting. With the default
workers it holds 32 blocks in flight a file (each slot 64 KB in and 64 KB out,
4 MB); more workers set by `BWA_MEM3_BGZF_THREADS` get 8 slots each, up to 256
(32 MB). `-1` keeps decoding on the reader's thread, even with an explicit
worker setting. Plain gzip has no block structure to split and decodes on one
thread; a long extra field, or one malformed after its `BC` subfield, can
temporarily start workers before the first read identifies it as plain gzip,
as described below. Plain text stays on one thread.
On a pipe or stdin, where a read can wait on the writer, the
reader reads more input only when the next block is not already queued, as the
one-thread reader does; once a block is queued, it queues only the complete
blocks already in its buffer, so the workers add no read the one-thread reader
would not make. A refill, on either reader, still reads until its 256 KB buffer
is full or the input ends: a writer that sends one block and then waits for the
aligner to consume it before sending more is not served until it has written
enough to fill that buffer or has closed the stream.

The bytes are the same blocks inflated by the same code, in the same order, so
output is byte-identical between the updated serial and parallel paths. Those
paths report damaged or truncated input on the same read call, after the same
bytes; `fast_reader_selftest` compares them call by call. Both reject inputs
the previous reader accepted: an empty (zero-ISIZE) block whose payload does not
inflate to nothing with CRC 0, which it skipped unread; a block whose deflate
data ends before the end its BSIZE gives (a BSIZE spanning two members, say),
whose remaining bytes it skipped; a block with a reserved header flag bit set,
which now goes to the gzip decoder (zlib-ng's inflate), and that rejects
reserved flag bits as RFC 1952 requires, as zlib's `gzread` under
`--legacy-reader` does (not every `gzip` tool does).
A file whose first member has `BC` only after another subfield, which the
previous reader read as plain gzip, is now recognized as BGZF and goes through
the same block checks as any other BGZF block: a well-formed one still decodes,
and one that fails a check is reported as damaged input. Separately,
`test/regression/thread_determinism.sh` compares `mem` output on BGZF input
with each setting against the plain-text run.

BGZF is multi-member gzip with a block size in each member's header, and a file
can mix the two: `cat reads.bgzf.gz more.fastq.gz` is a valid gzip stream. The
reader decodes block by block, on the workers if there are any, up to the first
member that is not a BGZF block. From that member on the gzip decoder reads the
rest of the stream on one thread, BGZF blocks included, so such a file gives the
bytes `gzip -dc` gives, with the fast reader and with `--legacy-reader`. Before
[#864](https://github.com/fg-labs/bwa-mem3/pull/864) the fast reader stopped
with a decode error at that member. A member is a BGZF block when its extra
field has the `BC` subfield, first or after other subfields, and its header has
no other optional field (file name, comment or header CRC) ahead of the deflate
data; a member with one goes to the gzip decoder, which reads past those fields.
A member whose extra field does not parse as subfields (a partial subfield
header, or a subfield running past the extra field's length, before or after
`BC`) is not a BGZF block either and goes to the gzip decoder, which still
checks its deflate data, CRC32 and size. Opening an input
reads its first 18 bytes only, so on a pipe the open does not wait for a long
extra field; if those bytes cannot tell whether `BC` follows another subfield,
or hold `BC` but not the subfields after it, the first read decides, and the
workers started for a file that turns out to be plain gzip stop there.

The reader also refills its input buffer only when the next block is not all in
it. Before, it refilled before every block, moving the rest of a 256 KB buffer
each time. On its own that makes reading a BGZF file single-threaded about 9%
faster on Graviton 4 (arm64, NEON tier).

Reading and parsing 5M reads (one file, 750 Mbp) on a Graviton 4 m8g.4xlarge
(arm64, NEON tier), without aligning (clang 19): 1.95 s before, 1.78 s with the refill change alone, and 0.93,
0.62, 0.46 and 0.37 s with 1 to 4 workers. The same reads as plain text take
0.41 s, so more workers add nothing. At `-t 16` the reader keeps up on one
thread, and whole runs (5M paired and single-end, clang 19; Graviton 4 (arm64,
NEON tier), Zen 4 and Sapphire Rapids (x86-64, AVX-512BW tier)) were unchanged in
wall time, CPU time and peak RSS.

Whole runs on the 96-core Graviton 4 (arm64, NEON tier; hg38, 5M reads as BGZF, `-K 100000000`,
clang 19, 6 interleaved runs a setting, medians of paired ratios): wall time
fell 14.4% single-end and 2.8% paired-end at `-t 64`, and 25.7% and 5.5% at
`-t 96`, with CPU time within 0.4% and peak RSS 0.1–0.37 GB higher; at `-t 16`
and `-t 32` the change was within 0.8%. With the workers,
`BWA_MEM3_READ_AHEAD=2` gained paired-end runs 0.1 point more at `-t 64` and
1.1 points more at `-t 96`; the default read-ahead was kept.

| Variable | Effect |
|---|---|
| `BWA_MEM3_BGZF_THREADS=N` | BGZF decode workers for each input file, 0 to 64, digits only; `0` inflates on the reader's own thread. The default is none up to `-t 16`; above that, each file gets `-t`/16 divided by the number of input files, rounded up, at most 4 (`-t 48` paired-end: 2 a file). The setting is ignored under `-1` and `--legacy-reader`; otherwise any other value, a sign or a space included, is reported on stderr (`WARNING: BWA_MEM3_BGZF_THREADS='…' is not a number from 0 to 64; ignoring it and using N`, N the default) and the default kept. `-1` keeps decoding serial regardless of this setting. Plain text is unaffected; plain gzip decodes serially, but an extra field longer than the 18-byte sniff can provisionally start workers, which stop when the full header contains no `BC` subfield or a malformed extra field. Output is the same either way. |

## Huge pages for the shared-memory index ([PR #657](https://github.com/fg-labs/bwa-mem3/pull/657))

On Linux, an index loaded from disk is advised `MADV_HUGEPAGE`, so the FM-index
and SA lookups can run on 2 MB pages (backing is best-effort: it depends on the kernel's
THP policy and available memory). The shared-memory segment that `bwa-mem3 shm` stages
was mapped with no advice, so even on a `/dev/shm` mounted `huge=advise` it sat on
4 KB pages, and an alignment attached from it used 26–33 % more CPU (25–32 % more
wall) than a disk load: hg38, 5M read pairs, `-t 16`, clang 19, on AMD Zen 4
(m7a.4xlarge, AVX-512BW) and AWS Graviton4 (m8g.4xlarge). The stager now advises
its mapping before it writes the segment (tmpfs fixes a page's size at first
write), and the attach advises its own mapping. On a `huge=advise` or
`huge=within_size` mount, shm-attached runs now match the disk-load CPU and wall
time; the default `huge=never` mount ignores the advice (see
[`shm` → Huge pages](../cli/shm.md#huge-pages-mount-devshm-with-hugeadvise-or-hugewithin_size)).
Output is byte-identical: the advice changes only how the kernel backs the
mapping.

## CIGAR generation

- **Certified band for equal-length regions ([PR #575](https://github.com/fg-labs/bwa-mem3/pull/575)).** The global re-alignment that builds
  each final CIGAR runs, for regions whose query and reference spans have equal length, in a
  band certified from the ungapped score, or skips the DP when that band is 0. Byte-identical
  by construction; see [Equivalence](equivalence.md#certified-cigar-band-for-equal-length-regions-default-byte-identical)
  for the argument. On 5M-pair WGS and WES slices (150 bp / 76 bp paired, hg38), whole-aligner
  wall at `-t 16` dropped 2.3 % / 3.9 % on AWS Graviton 4 (arm64, NEON tier), 2.0 % / 3.8 % on
  Graviton 3 (arm64, NEON tier) and 1.7 % / 2.1 % on AMD Zen 5 (x86-64, AVX-512BW tier), with
  record md5 identical to the previous `main`, also under both `--compat` targets. The
  timings were taken on an earlier revision of the PR whose generated hot code is unchanged.
- **Certified band for unequal-length regions ([PR #580](https://github.com/fg-labs/bwa-mem3/pull/580)).** The same certificate, with the best
  single-gap alignment as the lower bound, narrows the band for regions whose query and
  reference spans differ in length (never below the usual `|d| + 3` floor). Byte-identical by
  construction; see [Equivalence](equivalence.md#certified-cigar-band-for-unequal-length-regions-default-byte-identical).
  On the same slices, against the equal-length certificate, whole-aligner wall at `-t 16`
  dropped 0.50 % (WGS) / 0.14 % (WES) on AWS Graviton 4 (arm64, NEON tier) and 0.82 % (WGS) on
  AMD Zen 5 (x86-64, AVX-512BW tier; WES there was within that host's rep-to-rep noise), clang
  19.1.7, with record md5 identical, also under both `--compat` targets.
- **x86 wavefront boundary handling ([PR #651](https://github.com/fg-labs/bwa-mem3/pull/651)).**
  The AVX2 and AVX-512BW wavefront kernels of that global re-alignment
  (`ksw_global2`) now handle band-edge chunks as the NEON kernels do: a
  boundary chunk stores its direction bytes whole instead of lane by lane, the final score is
  read from the H ring once per diagonal, a band-edge chunk clear of row 0 and column 0 masks
  only its E and F edge lanes, and the ring slots are carried as loop state. The score lookup
  is cheaper too: AVX2 forms the index and looks it up in bytes before one widening convert, and
  AVX-512BW looks it up in the scores pre-widened to the lane width. With the cheaper kernels the
  int16 kernel is entered from band width 4 instead of 10 on both x86 tiers. Byte-identical by the same proof as the NEON
  kernels (the comment atop `src/ksw_global2_wave.h`). On a 5M-pair WGS slice (HG00096, hg38,
  150 bp paired) at `-t 16`, clang 19.1.7, whole-aligner wall (both changes together) dropped
  0.8 % on AMD EPYC 9R14 (Zen 4, AVX-512BW tier) and 1.2 % on the same host with the tier forced
  to AVX2, each over 5 interleaved rounds with record md5 identical. Split by the entry width on
  the AVX-512BW tier, the new kernels alone (width 10) were +0.2 %, width 6 -0.5 % and width 4
  -0.8 %; with the tier forced to AVX2, -0.7 %, -1.2 % and -1.2 %. On AMD EPYC 7R13 (Zen 3, AVX2 tier) it dropped
  0.4 %, which is within that host's code-layout noise (a layout-only control moved it 0.6 %).
  On Intel Xeon Platinum 8488C (Sapphire Rapids, AVX-512BW tier) it was neutral: +0.1 %, within
  that host's round-to-round noise of about 1 %, over 5 interleaved rounds with record md5
  identical. The gain is therefore an AMD one. ARM is unchanged.

## Extension switches

Off switches for byte-identical extension shortcuts that have no section of their own above.

| Variable | Effect |
|---|---|
| `BWA3_BSW_EXACT_STOP=0` | In the banded-extension lane-compaction drivers (NEON, AVX2 and AVX-512BW, 8- and 16-bit), run each lane until z-drop, an all-zero row, an empty band or the end of its target, instead of stopping it early and handing its slot to the next pair. With the stop on, a lane stops as soon as no later cell can change any of its six result fields (score, `tle`, `qle`, `gscore`, `gtle`, `max_off`). The 8-bit drivers also stop a lane, tested on every fourth row (on NEON also on other rows for a lane already tested for the first condition), as soon as its final `gscore` is bound to be at most its score minus the end bonus (`-L`; so only for an end bonus of at most 255, as no 8-bit score minus a larger one is nonnegative): every extension caller then clips the alignment at its best cell and reads neither `gscore` nor `gtle`, so the kernel may return those two as they were when the lane stopped, while the other four fields are unchanged. Default on; a value starting with `0` turns it off, and any other value (or none) leaves it on. It only chooses between paths whose alignment records are the same, so output is the same either way by design; the integration tests `exact lane stop: every field the callers read equals the plain wrapper and the pair alone, and lanes stop`, `exact lane stop: N bases and non-default matrices leave every field the callers read unchanged` and `exact lane stop, 16-bit: every field equals the plain wrapper and the pair alone, and lanes stop` compare each result with the plain wrapper, which never stops a lane, on every compacting tier the host has: every field the callers read for the 8-bit drivers with the stop on (and require that the clip-bound stop moved some clipped lane's `gscore` or `gtle`, and in the N-bases test, on each compacting tier with the stop on, that some clipped lanes came back with no `gscore`: lanes it stopped before they had one), every field for the 16-bit drivers and with the stop off. Another, `exact lane stop: a lane stopped on its last row is not counted as an early stop`, pins the stop counter of the 8-bit and the 16-bit drivers, which leaves out a lane stopped on its last row (it would have ended there anyway). The 16-bit drivers do not stop lanes where a gap cost (`-O`, `-E`, or open plus extend) is above 32767: their kernels load the costs as 16-bit values, so a larger one wraps, possibly to a negative cost the stop's bound does not cover; `exact lane stop, 16-bit: gap costs that do not fit int16 stop no lane` checks that no lane stops there and every field is unchanged. Nor do they stop lanes where an open plus extend is above 32769 plus the lowest cell score (32765 at the default `-B 4`): the NEON kernel opens a gap from a cell score that can be below 0 and subtracts without saturating, so a cost that close to 32767 wraps to a large positive gap score; `exact lane stop, 16-bit: gap costs whose gap open can wrap stop no lane` checks that no lane stops there and every field is unchanged, and that lanes still stop with costs just below the limit. In the AVX2 and AVX-512BW drivers the six-field test's candidates are the lanes that have a `gscore` (it needs `B < gscore`), and on the rows the clip-bound stop is tested they also include the lanes without one; neither that mask nor the counter changes which lanes stop, so the measurements that follow still describe the stop. The six-field stop in the 8-bit drivers, measured when it was added against the same binary with the stop off (clang 19, `--compat=bwa-mem2 -t 16`, median total CPU of interleaved runs, SAM identical): Graviton 4 (NEON) hg38 5M paired-end −1.03% (3 runs; 5M single-end −1.51%, chr21 simulated −2.08%); Zen 4 at AVX-512BW hg38 5M paired-end +0.53% (5 runs, within noise; chr21 simulated −0.4%; kept so every compacting tier stops lanes the same way). The clip-bound stop, measured against the build before it (clang 19.1.7, `-t 16`, 6 interleaved runs, SAM identical): Graviton 4 (NEON) hg38 5M paired-end −0.20% CPU (5M single-end −0.25%), Sapphire Rapids at AVX-512BW −0.13% (−0.29%) and with AVX2 forced −0.30% (−0.49%), Zen 4 at AVX-512BW 0.00% (within its A/A run-to-run noise). |
| `BWA3_PROBE_RUNG_MIN_GROUPS=<n>` | The certified adaptive band's probe rung (default on; `--no-band-cert` turns the certificate off) scores eligible extension pairs in buckets by the band width they need, one kernel call per bucket. A bucket holding fewer than `n` lane groups of pairs carries them up to the next wider bucket, and a top bucket still below that floor is not called: its pairs go to the ordinary extension ladder, as pairs the rung does not certify do. Default 4; `0` carries up only each non-top bucket's partial last lane group. Lane groups contain 64/32/16 pairs for 8-bit AVX-512BW/AVX2/SSE or NEON, half as many for 16-bit. The floor uses the selected tier's lane count before any small-call routing or dedup reduces the kernel call. A malformed or negative value is reported (`ERROR: BWA3_PROBE_RUNG_MIN_GROUPS="…" is not a non-negative integer; using 4.`) and takes the default. The floor only chooses which pairs the rung scores; a pair it certifies gets the ladder's fields and every other pair is scored by the ladder, so output is the same at every value by design. With `BWA3_PROBE_RUNG_STATS=1`, each bucket that holds pairs prints one `[probe-rung]` line on stderr, with fields `cap` (admissible ceiling), `width` (bucket ceiling), `lanes` (lane-group size), `top` (last bucket), `raw` (new pairs), `incoming`/`outgoing` (carry), `count` (pairs selected), and `ladder` (1 for hand-off to the ordinary ladder, 0 for a probe call). `test/regression/band_cert_identity.sh` checks the routing at floors of 0, 1, 3, the default, 100000 and 2147483647 (the largest, whose pair count must not wrap) from those records, each against `--no-band-cert`. |
| `BWA3_PROBE_RUNG_LANE_BAND=0`\|`1` | In the certified adaptive band's probe rung, each pair of a bucket call has a band need (its probe band plus the clip slack the certificate needs, never above the bucket's width). `1` runs a bucket call's pairs below the bucket's width where their needs allow and certifies each pair at its own need. The width a pair runs at depends on the kernel path. Lane-group counts in this description refer to the kernel that actually runs the call: on Zen 4, small AVX-512BW calls route to AVX2 by default (see `BWA3_BSW_SMALL_NARROW`), so 17-32 16-bit pairs can take AVX2's per-pair compaction path even though they fit one AVX-512BW lane group. The plain batch wrappers and the AVX2 8-bit lane-compaction driver run each lane group at the widest need among its pairs; a call takes the plain wrappers for 8-bit and 16-bit on the SSE and AVX tiers, for 16-bit on NEON, AVX2 and AVX-512BW when it has at most one lane group of pairs or 16-bit compaction is off (it is on by default on those tiers), and for 8-bit on NEON and AVX-512BW when it has one lane group or runs below the 8-bit lane-compaction floor. The NEON and AVX-512BW 8-bit lane-compaction drivers, and the 16-bit lane-compaction drivers (NEON, AVX2 and AVX-512BW, for a 16-bit call of more than one lane group with compaction on), run each pair at its own need. The 8-bit rung calls (bucket widths of at most 30) are below the 8-bit drivers' default compaction floor (bands of 31 and up), so in a default run they take the group-width paths; `0` runs and certifies every pair of the call at the bucket's width. A group shares one width because the kernels compute one column range per group and take their unmasked cell loop only inside every lane's band. Default `1`. Measured with it on versus off (same binary, 5M-pair hg38 WGS slice paired-end and single-end, and simulated chr21 pairs): 0.09–0.26% less CPU on Graviton 4 (arm64, NEON); 0.07–0.17% fewer instructions on Zen 4 with the AVX2 kernels and 0.03–0.07% fewer on Zen 4 and Sapphire Rapids with the AVX-512BW kernels, where the CPU-time change is within run-to-run noise. A value above `1` is reported (`ERROR: BWA3_PROBE_RUNG_LANE_BAND="…" is not 0 or 1; using 1.`), and a negative or malformed one (`ERROR: BWA3_PROBE_RUNG_LANE_BAND="…" is not a non-negative integer; using 1.`); either takes the default. A pair that certifies is given the full-width ladder's fields and a pair that does not goes to the ladder, so output is the same either way by design (the certificate argument); certifying at the pair's own need can only send more pairs to the ladder. `test/regression/band_cert_identity.sh` checks it end to end: `1` and `0`, at the default parameters and at a rung cap of 20, and `1` at `-L -20`, each byte-identical to `--no-band-cert`. With `BWA3_PROBE_RUNG_STATS=1`, each bucket call that ran also prints `[probe-rung-lanes] width=… lane_band=… count=… need_sum=… failed=… narrow=… hist=…` on stderr: the bucket's width, whether band needs were on, the pairs, the sum of their band needs (a need below 0, which only a negative clip penalty could give, is reported as 0; `mem` refuses a negative `-L`), how many failed to certify, how many lane groups and lanes the kernels set up below the bucket's width (counted by the kernels; the regression requires some with `1` and none with `0`), and the band needs as `need:pairs` pairs. The unit tests `bandedSWA band needs: each lane scores as it does alone at its group's width` and `bandedSWA band needs: a lane moved into a group does not widen the group's resident lanes` check every result field of the kernel copies against the pair scored alone. |
| `BWA3_BSW16_PROBE_MAXLEN=<n>` | In the certified adaptive band's 16-bit extension ladder, a pair whose shorter side (the smaller of its query and target lengths) is at least `n` skips the narrow rung and starts at the full band (`-w`): such pairs rarely certify at the narrow width (on long single-end reads of 53–1040 bp the rung accepted 55–81% of the pairs shorter than 96 bases but at most 10% from 224 on), and each one it rejects then runs the full band as well. Default 160; `0` keeps every pair on the narrow rung. Certified ladder only: `--adaptive-band`'s narrowing rung is untouched. A pair that skips runs the non-adaptive ladder, which the certified ladder is byte-identical to, so output is the same either way by design; `test/regression/band_cert_identity.sh` compares `0`, `1` and `160` with `--no-band-cert`, and checks from the `[probe-rung-skip16] side=… maxlen=… skipped=… of=… ran=…` records that `BWA3_PROBE_RUNG_STATS=1` prints (one per 16-bit ladder, after its narrow rung's call) that no pair skipped at `0`, every pair skipped at `1`, and at least one slice mixed skipped and non-skipped pairs at `160`. `ran` is the caller's derived count (`of - skipped`), checked at all three cutoffs; it is not an independent count from the kernel. A malformed or negative value is reported (`ERROR: BWA3_BSW16_PROBE_MAXLEN="…" is not a non-negative integer; using 160.`) and takes the default. |
| `BWA3_BSW_SMALL_NARROW=0\|1` | At the AVX-512BW tier, run banded-extension calls that fit one AVX-512BW lane group (64 or fewer 8-bit pairs, 32 or fewer 16-bit pairs) on the AVX2 kernel instead. On by default only on AMD family 0x19 (Zen 3 and Zen 4; only Zen 4 has AVX-512), which executes each 512-bit operation as two 256-bit halves, so a call that leaves most of a 512-bit lane group empty runs faster on the AVX2 kernel. Off by default on every other CPU, including Zen 5 and Intel, where the AVX-512BW kernel was faster at every 8-bit call size when timed per call on Zen 5 (EPYC 9R45) and Sapphire Rapids (Xeon 8488C) (hg38 5M paired-end, `--compat=bwa-mem2 -t 16`, kernel seconds by pairs per call, clang 19); only 16-bit calls of 8 or fewer pairs ran faster on the AVX2 kernel there (0.74 against 0.96 s on Zen 5, 1.85 against 1.97 s on Sapphire Rapids). `1` or `0` forces it on or off; an unset or empty value keeps the CPU default silently, and any other value is reported (`[W::bwa-mem3] ignoring BWA3_BSW_SMALL_NARROW=… (expected 0 or 1)`) and the CPU default applies. Both kernels produce identical results, so output is the same either way by design. The AVX2 kernel objects it builds use the AVX-512BW objects' DP scratch rather than allocating their own. Measured with that shared scratch on a 16-vCPU Zen 4 host (EPYC 9R14), built with clang 19, run with `--compat=bwa-mem2 -t 16`, 12 rotated runs per arm, paired medians, SAM identical on every run: against the same binary with it off, +0.01% CPU on hg38 5M paired-end and −0.79% single-end, for 0.14 GB more peak RSS paired-end (0.17 GB single-end). Earlier measurements on the same host type, before the scratch was shared: when it was added (median total CPU of 3 interleaved runs), 1.1–1.9% less CPU than the build before it (hg38 5M paired-end −1.9%, 5M single-end −1.5%, chr21 simulated −1.4%, chr21 real −1.1%), and against the same binary with it forced off −1.4% (chr21 real), +0.1% (5M paired-end), −0.9% (5M single-end) and −0.9% (chr21 simulated), with the extension kernel's own time lower on every set; a later same-binary A/B (on against off, 12 interleaved runs, paired medians) gave −0.40% CPU on hg38 5M paired-end, −0.06% single-end, −0.99% chr21 real and −0.23% chr21 simulated, for 0.29 GB more peak RSS on 5M paired-end (+2.2%; 0.20 GB single-end). Sharing the scratch took 0.13 GB off that peak RSS on paired-end (0.03 GB single-end) at the same CPU within noise (+0.11% paired-end, −0.65% single-end); the latest runs do not reproduce the larger CPU savings measured when it was added. Zen 3 and Graviton 4 never run the AVX-512BW tier, and on Zen 5 and Sapphire Rapids the host check is false, so by default all four run the unchanged code path (`BWA3_BSW_SMALL_NARROW=1` still forces the AVX2 routing on Zen 5 and Sapphire Rapids). |
| `BWAMEM3_DEDUP=off\|on\|auto` | Extension-DP job dedup (same values as `--dedup`, which takes precedence): score each distinct `(query, target, h0)` job once per batch and copy the result to its duplicates. `auto` by default on every architecture (measures the net benefit at runtime and latches on or off). Older spellings are accepted too, here and in `--dedup`: `0` for `off`, `1` and `perbatch` for `on`, `4` and `net` for `auto`; `2` and `3` (removed modes) select `auto` with a `[dedup] mode '…' (crossbatch/adaptive) was removed; using 'auto'` note. Any other value, or an empty one, is reported (`[W::mem_dedup_configure] BWAMEM3_DEDUP: expected off\|on\|auto, got '…'; using the default (auto)`) and the default applies (an unrecognized `--dedup` value is an error). Alignment records are the same in every mode by design; the `@PG` header line records the command line, so a `--dedup` value shows there, while `BWAMEM3_DEDUP` leaves `@PG` unchanged. Measured at `-t 16` on hg38 5M, forced on versus off: 1.6% less wall on Graviton 4 (arm64, NEON; before the in-place scoring, every-byte fingerprint and open table). On Sapphire Rapids, Zen 3 and Zen 4 (AVX2 and AVX-512), `auto` versus `off` (clang 19, `--compat=bwa-mem2`, 4–8 interleaved runs per cell with an off-versus-off control, alignment records identical): it latches on for hg38 5M paired- and single-end, within noise to 0.7% faster (0.7% less CPU on Sapphire Rapids single-end, outside noise); on a low-duplicate chr21 input it latches off within 24 batches and is within noise of `off`, where forcing dedup on costs ~1%. |

## Mate rescue

Byte-identical changes to mate rescue, the batched Smith-Waterman of a read's
mate against the reference window its insert size allows. Output was verified
identical (md5 of the non-`@PG` records) to the previous `main` on 5M-pair WGS and
WES slices (150 bp paired, hg38) at the default scoring on AWS Graviton 4 (NEON),
both sides run at `-t 16 -K 160000000` (a pinned `-K` fixes the batch composition,
which the insert-size estimate, and so rescue and pairing, depend on). The x86
port of pruning and banding was verified the same way against v0.13.0 on the same
slices, from multi-tier builds (`BASELINE_ARCH=avx2`, clang 19), on AMD EPYC 7R13
(Zen 3, kswv at the AVX2 tier) and AMD EPYC 9R45 (Zen 5, kswv at the AVX-512BW
tier); on both, the filter is the SSE4.1 / SSSE3 port and the band kernel the
AVX2 one. That real-data check predates the x86 hookup of the repeated-job
reuse below, whose x86 identity rests on CI only. CI's x86 checks run on a
generated fixture only, not on real data: the x86 rows (AVX2 build) run
`rescue_prune_identity.sh` under forced AVX2 and AVX-512BW kswv tiers
(AVX-512BW where the runner has it) and the filter and band harnesses on
generated jobs.

- **Exact rescue pruning.** Before a rescue job is staged, a filter bounds the
  best local score from the exact K-mer matches between the mate and the window.
  A job proven unable to reach the rescue threshold (`min_seed_len * a`) is not
  run and takes the ordinary failing-rescue path; otherwise only the rows that
  can hold an alignment at that threshold are computed, which reproduces every
  field the rescue consumes (score, positions, suboptimal score). Derived for any
  scoring whose mismatch penalty (`-B`), deletion open alone and insertion open
  plus extend each cost at least four matches, the insertion strictly more, with
  a threshold above four matches and each gap type's open plus extend at most
  255 (the byte kswv's 8-bit kernels hold it in): the default
  `-A 1 -B 4 -O 6 -E 1`, and for example `-O 8 -E 2`, where the bound counts
  exact 5-mers (`rescue_prune_params::from` states the conditions). Where every
  separator costs more, the bound counts longer K-mers, which cuts random hits
  4x per step: K - 1 matches may cost at most the mismatch penalty, the
  deletion open and the insertion open plus extend, so `-B 6` counts 7-mers and
  `-x intractg` 8-mers, the longest any filter takes, wherever the SIMD filter
  runs (`BWA3_RESCUE_PRUNE_KMAX`), under `--meth` too where it prunes
  (aarch64), on converted copies and under the relation alike; the genomic
  and neutral `--meth` defaults admit only 5-mers and collapsed scoring
  (`-B 2`) is refused, so there it takes `-B 5` or more. Other
  scorings, windows or mates with an N, mates over 1024 bases and windows over
  30000 rows keep the full window. Jobs under `--rescue-kmer` bypass exact
  pruning, but its own k-mer anchor path can still narrow the window. Jobs on
  kswv's 16-bit kernels (a mate too long for the 8-bit ones at the run's `-A`)
  are pruned too: the bound is on scores, not SIMD lanes. Under
  `--meth` it runs on aarch64 only. With EM-seq chemistry it matches
  C-to-T (or G-to-A) converted copies of the window and the mate, at
  `--meth -B 4` and the genomic and neutral scorings; with TAPS chemistry
  (mostly unconverted reads, where converted copies leave little to prune) it
  matches the exact relation of the genomic and neutral matrices instead (a
  read T may pair with a reference T or C on the top strand, a read A with a
  reference A or G on the bottom one, every other base only with itself), at
  its default neutral scoring and at genomic scoring. The collapsed scoring
  (the `--meth` default) keeps the full window under either chemistry. It runs where a
  SIMD filter carries it: on aarch64 (NEON) and on the x86 AVX2 and AVX-512BW
  builds (an SSE4.1 / SSSE3 port of the filter), at every seed length except
  from `-k 25` at the AVX-512BW kswv tier (at any `-A`), where the 64-lane kswv
  is cheap enough that the filter costs more than it saves (wgs-5M and wes-5M,
  prune on vs off at `-k 25` to 40, on an x86_64 host at the AVX-512BW
  tier). The SIMD filters cover every
  admitted scoring with `-A` of at most 16; the others run a scalar filter,
  which pays on aarch64 but not against x86's kswv, so x86 keeps the full window
  there (wgs-5M and wes-5M at `-O 8 -E 2` and `-x intractg`: a gain on
  an aarch64 host at the NEON tier, a loss on the x86_64 AVX-512BW host).
  Elsewhere the full window is always computed.
  ([#541](https://github.com/fg-labs/bwa-mem3/pull/541); x86:
  [#538](https://github.com/fg-labs/bwa-mem3/pull/538); 16-bit jobs and the
  AVX-512BW seed-length gate: [#542](https://github.com/fg-labs/bwa-mem3/pull/542);
  the TAPS relation: [#546](https://github.com/fg-labs/bwa-mem3/pull/546); K-mers longer than 5:
  [#548](https://github.com/fg-labs/bwa-mem3/pull/548))
- **Banded rescue DP (NEON, AVX2).** For a narrowed job, the rescue DP runs only
  inside the diagonal bands of the K-mer components that can reach the
  threshold, 16 bands per NEON vector or 32 per AVX2 vector, and the job's
  score, end positions and suboptimal score are reassembled from the bands'
  per-row maxima. A per-job
  cost model keeps the full hull when banding would not pay. Same scope as the
  pruning on 8-bit jobs, at every scoring it admits; under `--meth`, by
  default (`BWA3_RESCUE_BAND_METH`), only where it filters under the relation
  (TAPS), with each hypothesis's bisulfite matrix. The kernels take the run's
  match, mismatch and both gap types' costs.
  ([#541](https://github.com/fg-labs/bwa-mem3/pull/541); AVX2:
  [#538](https://github.com/fg-labs/bwa-mem3/pull/538); kept to 8-bit jobs
  when pruning took in 16-bit ones: [#542](https://github.com/fg-labs/bwa-mem3/pull/542);
  under `--meth` with TAPS pruning: [#546](https://github.com/fg-labs/bwa-mem3/pull/546); K-mer
  components: [#548](https://github.com/fg-labs/bwa-mem3/pull/548))
- **Banded start recovery (NEON, AVX2).** The second rescue pass, which finds where
  the best alignment starts, runs in a diagonal band derived from the first
  pass's score and end: an alignment of that score can hold only a bounded
  number of gapped bases, so the band holds it, and the first row and column
  reaching the score are the same as in the full pass. Used for every 8-bit job
  (banded or not in the first pass, at any seed length and any scoring the band
  kernels take, including ones the pruning refuses, such as `-B 3`) when the
  band is cheaper than the full pass; under `--meth`, with the bisulfite
  matrices, by default (`BWA3_RESCUE_BAND_METH`) on x86 in every `--meth`
  run but a `--meth-context cpg` one (never banded), and on aarch64 wherever
  `--meth` does not prune on converted copies (at collapsed scoring, and with
  TAPS chemistry, pruned or not).
  ([#541](https://github.com/fg-labs/bwa-mem3/pull/541); AVX2:
  [#538](https://github.com/fg-labs/bwa-mem3/pull/538); TAPS with pruning: [#546](https://github.com/fg-labs/bwa-mem3/pull/546))
- **11-op rescue cell (NEON, AVX2, AVX-512BW; 8- and 16-bit).** When the
  open-plus-extend sums (`-O` + `-E`) of insertions and deletions are equal and
  fit the kernel's lane (a byte for the 8-bit kernels), and no gap cost is
  negative, the rescue kernels build each cell from the score before the in-row
  gap and open both gaps from one subtract: 11 vector operations per cell instead
  of 13 in the NEON 8-bit kernel (one max/subtract fewer per cell, and no
  reference-padding mask, in the others), and row i+1 no longer waits on row
  i's gap chain. Every score and position it emits is unchanged: output (md5 of
  the non-`@PG` records) matched `BWA3_RESCUE_FSCAN=0` on the same 5M-pair WGS
  and WES slices, at `-t 16 -K 160000000`, at the default scoring (8-bit bodies)
  and at `-A 2` (every rescue job on the 16-bit bodies), on AWS Graviton 4
  (NEON), AMD EPYC 7R13 (Zen 3, AVX2) and AMD EPYC 9R45 (Zen 5, AVX-512BW).
- **AVX2 and AVX-512BW rescue kernels: signed-domain 8-bit cell, deferred 16-bit query end.**
  x86 has no unsigned-plus-signed saturating add, so the AVX2 and AVX-512BW
  8-bit FScan bodies now keep their scores as H - 128 in signed bytes, where each cell scores with
  one signed saturating add instead of a biased add and a de-biasing subtract
  (as NEON's USQADD body does; `BWA3_RESCUE_USQADD=0` restores the biased form).
  Each is selected only when every gap constant fits a positive signed byte, i.e.
  the open-plus-extend sum is at most 127; above that the biased body runs even
  with `BWA3_RESCUE_USQADD` on.
  The AVX2 16-bit body finds each row's query end after the row, from per-block
  checkpoints of the row maximum, instead of tracking it in every cell. Every
  score and position is unchanged: output (md5 of the non-`@PG` records)
  matched v0.13.0 on the 5M-pair WGS slice at `-t 16 -K 160000000` (the same
  fixed batch size, and so the same batches, in both runs) on AMD EPYC 7R13
  (Zen 3, AVX2): the signed-domain cell at the default scoring (also with
  `BWA3_RESCUE_USQADD=0`), `-B 6`, `-O 8 -E 2`, `-x intractg`, `-k 25`,
  `-A 2` and `-A 3 -B 12 -O 18 -E 3`; the deferred query end at the default
  scoring, `-A 2` (every rescue job on the 16-bit body), `-A 2 -B 6`,
  `-A 2 -B 8 -O 12 -E 2` and `-A 3 -B 12 -O 18 -E 3`. The AVX-512BW 8-bit
  body takes the same signed domain by the same argument; its gate is the kswv
  unit tests on an AVX-512BW host. The NEON and SSE4.1 kernels are unchanged.
  ([#542](https://github.com/fg-labs/bwa-mem3/pull/542); AVX-512BW:
  [#546](https://github.com/fg-labs/bwa-mem3/pull/546))
- **Fused, two-row banded cell (NEON, AVX2).** The banded rescue DP uses the same
  fused cell (both gaps opened from one saturating subtract), steps two rows at
  a time, and reads the query end directly rather than from a per-row snapshot.
  Same scope as the banded DP; every value the rescue reads is unchanged.
- **Skipped or incremental post-rescue dedup.** After each rescue, the mate's
  region list was sorted and deduplicated again, including after rescues that
  added nothing. A dedup that finds every reference end distinct and drops
  nothing is a fixed point, so repeating it on the unchanged list is skipped;
  adding one new region to such a list is done in one linear pass when that
  region's reference end is distinct, it forms no redundant pair, and no two
  regions share a score, reference start and query start, and by the full
  dedup otherwise. The output of every dedup is unchanged. Runs on every
  architecture and at every scoring; it is covered by the Graviton 4 check
  above and, since v0.13.0 predates it, by the Zen 3 and Zen 5 x86 checks, as
  well as by the dedup unit tests and `rescue_prune_identity.sh` on a generated
  fixture in CI (AVX2, and AVX-512BW where the runner has it).
  ([#537](https://github.com/fg-labs/bwa-mem3/pull/537))
- **Band planning from the filter's own components (NEON, x86).** Band planning
  takes the diagonal components at the rescue threshold from the SIMD filter,
  which has just found them, instead of rescanning the filter's per-diagonal
  arrays; it skips components that cannot hold a higher threshold, and the
  filter returns its previous decision for a job repeating the previous one
  byte for byte. Plans and decisions are unchanged.
  ([#537](https://github.com/fg-labs/bwa-mem3/pull/537); x86:
  [#538](https://github.com/fg-labs/bwa-mem3/pull/538))
- **Repeated rescue jobs answered from an earlier result (NEON, x86).** A rescue
  job that repeats one of the thread's last eight filtered jobs byte for byte,
  the same mate against an identical window as anchors in identical repeat
  copies produce, reads that job's rescue-kernel result instead of being
  enqueued again. The filter's key of the inputs picks the candidates, and the
  staged window, mate, lengths, score gate and hull offset are compared byte
  for byte before a result is reused, so every value the rescue reads is
  unchanged. `BWA3_RESCUE_REPEAT=0` turns it off.
  ([#537](https://github.com/fg-labs/bwa-mem3/pull/537); x86:
  [#538](https://github.com/fg-labs/bwa-mem3/pull/538))
- **Window bounds only after the rescue.** The step that reads rescue results
  back computed each job's reference window again, bases included, though it
  needs only the clamped bounds and the contig; the bases are now fetched only
  for the rare job that falls back to the scalar aligner.
  ([#537](https://github.com/fg-labs/bwa-mem3/pull/537))
- **Rescue window prefetch.** The reference windows mate rescue will fetch for
  a pair are hinted to the cache two pairs ahead (every window of a read's top
  anchor lies within the largest usable insert-size bound of it). Pure hints;
  skipped when the insert-size model is too loose for the span to be small.
  ([#537](https://github.com/fg-labs/bwa-mem3/pull/537))
- **Candidate rows only in the 8-bit `score2` scan (NEON, AVX2, AVX-512BW).**
  After the forward pass, the 8-bit rescue kernels find each lane's suboptimal
  score (`score2`, `te2`) by walking that lane's row maxima. Rows below the
  rescue threshold change nothing there, so the kernels first mark the rows at
  or above it, eight per byte for every lane at once, and each lane walks only
  its marked rows. Output unchanged (the same rows run the same updates);
  kswv pass-0 time -1.9% on AWS Graviton 4 and about -2% to -4% on AMD Zen 4
  (AVX-512BW), 5M-pair WGS slice at `-t 16`.
  ([#606](https://github.com/fg-labs/bwa-mem3/pull/606))
- **Rescue skip set as four position intervals.** Before rescuing a mate around
  an anchor, both rescue steps decide per orientation whether a mate region
  already lies at a proper-pair distance, which walked the mate's whole region
  list per anchor, twice, with an orientation-dependent lookup per region. For
  a fixed anchor each orientation's distance window is one interval of region
  start positions, so the test is now four range compares per region; the set
  computed before the rescue kernels is reused after them while the mate's
  list is unchanged; and a list that many anchors rescue into is sorted once
  and answered with four binary searches per anchor. The skip sets are
  unchanged (`BWA_MEM3_DEBUG_RESCUE_SKIP_XCHECK` compares every one against
  the per-region test). `BWA3_RESCUE_SKIP_REUSE=0` turns off the reuse and the
  sorted list. Once a rescue has changed the mate's list, the later anchors'
  skip sets come from a sorted copy of its start positions that each rescue
  updates with the regions it added, instead of a scan; when a rescue's dedup
  removes a region, the copy is discarded and the remaining anchors scan. On
  AWS Graviton 4 (NEON), clang 19.1.7, 5M-pair WGS slice at `-t 16`: user+sys
  CPU -0.18% and wall -0.19% against the scan in the same binary, CPU -0.11% to
  -0.12% and wall -0.10% to -0.13% against the previous build; on AMD Zen 4
  (AVX-512BW) within run-to-run noise. `BWA3_RESCUE_POST_RB_INDEX=0` turns it
  off; it needs `BWA3_RESCUE_SKIP_REUSE=1` (the default).
- **Fewer vector ops around the banded rescue DP and in the filter (NEON).** The
  band kernel's query-end scan keeps each lane's last match with one select per
  cell and no live mask (a lane's dead cells all lie below its live ones); pass 0
  writes te, held as bytes, once per run of improving rows instead of on every
  row; and each pass runs its own copy of the kernel. The pruning filter runs its
  whole blocks of hit rows without the last block's lane mask. Output unchanged;
  on AWS Graviton 4, 5M-pair WGS slice at `-t 16`: band pass 0 -2.7%, pass 1
  -1.4%, filter -2.1%, user CPU -0.44%.
  ([#623](https://github.com/fg-labs/bwa-mem3/pull/623))
- **Rescue kernel buffers apart modulo 4 KiB (x86).** The rescue kernels' three
  column rails were three allocations of one size, and the x86 8-bit kernels'
  per-call query buffer a fourth. Where they land modulo 4 KiB is up to the
  allocator, and all four could share one offset. A cell's stores to two rails
  then matched the next cell's loads from the others on address bits 11:0, and
  the core held the loads until the stores resolved. The rails are now one
  block, 1 KiB apart modulo 4 KiB, and the query buffer is placed 3 KiB off
  them whatever the allocator returns. Layout only: SAM records were identical
  to `main` on every timed run below, and the rescue kernels' per-pair results
  matched field for field at both tiers. On AMD Zen 4
  (m7a.4xlarge), clang 19.1.7, 5M-pair WGS slice at `-t 16`: at the AVX-512BW
  tier kswv pass 0 -6.6%, wall -0.9%, user+sys CPU -1.0%; at forced AVX2 pass 0
  -1.5%, wall and CPU flat. The NEON rails move too, with no measured effect:
  on Apple M2 Max, the rescue kernel run in isolation on 100, 150 and 250 bp
  pairs was neutral.
  ([#658](https://github.com/fg-labs/bwa-mem3/pull/658))

| Variable | Effect |
|---|---|
| `BWA3_RESCUE_PRUNE=0` | Turn off exact rescue pruning and the banded passes: every rescue window runs in full through the rescue kernel (the reference path for identity checks). `--rescue-kmer`, which narrows windows on its own, is unaffected. Default on where pruning runs. |
| `BWA3_RESCUE_PRUNE_MAX_HITS=<n>` | Keep the full window when the mate and window share more than `n` exact K-mer hits, where the filter would cost more than it saves (default 1500 on Apple silicon and 1000 elsewhere, wherever the pruned windows are banded at pass 0, i.e. aarch64 and the x86 AVX2 and AVX-512BW tiers with banding on (a pass-0 `BWA3_RESCUE_BAND_COST` above 0) at a scoring the band kernels take (on x86, each gap type's open plus extend at most 127), unless a `--meth` run leaves its pruned windows unbanded, as EM-seq does by default; 400 otherwise; [#541](https://github.com/fg-labs/bwa-mem3/pull/541), TAPS: [#546](https://github.com/fg-labs/bwa-mem3/pull/546), K-mers: [#548](https://github.com/fg-labs/bwa-mem3/pull/548)). It only chooses between exact paths, so output does not depend on its value by design. ([#863](https://github.com/fg-labs/bwa-mem3/pull/863), [#1075](https://github.com/fg-labs/bwa-mem3/pull/1075)) |
| `BWA3_RESCUE_PRUNE_KMAX=<n>` | The longest K-mer the filter may count where the scoring admits it, from 5 to 8 (values outside act as the nearer end): default 8 on aarch64 and the x86 AVX2 and AVX-512BW builds (`--meth` included), 5 elsewhere (where nothing is pruned). The default scoring and the genomic and neutral `--meth` defaults admit only 5; collapsed `--meth` scoring (`-B 2`) is refused. It only chooses between exact paths, so output does not depend on its value by design. ([#548](https://github.com/fg-labs/bwa-mem3/pull/548)) |
| `BWA3_RESCUE_PRUNE_REL=<n>` | Under `--meth` at the genomic and neutral scorings (on x86 only where `BWA3_RESCUE_PRUNE_METH_X86` admits the run: 1 for converted copies, 2 for the relation), how the filter relates bases: `1` (default) the exact relation for TAPS chemistry and converted copies for EM-seq, `0` converted copies only (TAPS is then not pruned), `2` the relation for every such run; values above 2 act as 2. It only chooses between exact paths, so output does not depend on its value by design. ([#546](https://github.com/fg-labs/bwa-mem3/pull/546)) |
| `BWA3_RESCUE_PRUNE_METH_X86=<n>` | On x86, let a `--meth` run prune its rescue windows as aarch64 does, wherever the SIMD filter runs and at any `-k`: `0` none (every rescue window runs in full through the rescue kernel, with the second pass banded, `BWA3_RESCUE_BAND_METH`), `1` a run that filters on converted copies (EM-seq chemistry), `2` also a run that filters under the exact relation (TAPS, `BWA3_RESCUE_PRUNE_REL`). Unset, it is `1`, except `0` on AMD Zen 5 when the rescue kernel runs at the AVX-512BW tier (Zen 5 forced to AVX2 takes `1`). With pruning on, an EM-seq run keeps banding its second pass only, a TAPS run bands its pruned parents, the rescue jobs of each hypothesis that hold a narrowed window are length-sorted, and an EM-seq run samples each window's hits before filtering it (`BWA3_RESCUE_PRUNE_PROBE`). Measured at `-t 16` (clang 19.1.7), user+sys CPU, `1` vs `0` on the same binary, 6 to 10 interleaved reps per host, output identical in every cell: on a 5.18M-pair EM-seq set of 68 bp reads (hg38, genomic scoring) AMD Zen 3 (AVX2) -3.5%, Zen 4 -2.9% at the AVX-512BW tier and -3.5% at forced AVX2, Intel Sapphire Rapids (AVX-512BW) -3.7%; Zen 5 -4.0% at forced AVX2 but +2.3% at its AVX-512BW tier, where the filter costs more than the 64-lane rescue kernel saves; the same set at `-k 25` Zen 4 (AVX-512BW) -3.6%, Sapphire Rapids -5.4%, Zen 5 (AVX-512BW) -0.8%; on 2M simulated 150 bp EM-seq pairs on chr21, where nearly every window is kept in full without being filtered, -0.5% to +0.6% (within noise; -0.01% pooled over those four hosts); on the same reads as TAPS `1` takes the unpruned path, and `2` costs +5.1% to +10.2% on every host, which is why `1` leaves the relation out. As first measured (both chemistries pruned, the second pass unbanded on top of EM-seq pruning, no sampling) it did not pay: -2.0% to +5.0% on the 68 bp set and +4% to +9% on the chr21 reads. Values above `2` are reported and the default used. aarch64 ignores it. It only chooses between exact paths, so output does not depend on its value by design; `rescue_prune_identity.sh` and `rescue_prune_meth_identity.sh` compare every value with the reference. |
| `BWA3_RESCUE_PRUNE_PROBE=<n>` | In a `--meth` run that prunes on converted copies at K = 5 (EM-seq; on x86 where `BWA3_RESCUE_PRUNE_METH_X86` admits converted copies: `1` or `2`, or unset on any host but Zen 5 at the AVX-512BW tier): before filtering a rescue window, count the mate's 5-mer hits on a quarter of its rows, and keep the full window without filtering when that estimate is above `n` percent of the hit gate (`BWA3_RESCUE_PRUNE_MAX_HITS`); a job too large to be under it at any usual hit density (more than 240 cells per hit of the threshold: at the defaults a 150 bp mate against 530 window rows on x86, about 790 on aarch64) is kept in full without being counted. Default `80` on x86 and `120` on aarch64; `0` filters every job. Three-letter copies put many windows over or near the gate, where the filter proves little, and on x86 the filter's scan of such a window costs about a third of the rescue kernel's work on it. The NEON filter costs less next to the rescue kernel, so aarch64 turns away only windows estimated above the gate itself: on Graviton 4 (NEON, clang 19.1.7, `-t 16`, genomic scoring) the filter plus rescue-kernel time on 2M simulated 150 bp EM-seq pairs on chr21, where 99% of windows are over the gate, drops from 137.3 to 134.6 thread-seconds, while on a 5.18M-pair EM-seq set of 68 bp reads (hg38) it is unchanged (178.1 to 177.8); `80` would cost that set 8 thread-seconds by turning away windows the filter narrows. It only chooses which windows are filtered, and a window kept in full is exact, so output does not depend on its value by design. |
| `BWA3_RESCUE_PRUNE_WIDE=<mask>` | On x86, which stages of the rescue filter (K = 5) run wider than 128 bits, as a bit mask: `1` the hit-row scan over 64 rows (AVX-512 with VBMI and VBMI2), `2` the first hit layer over 32 rows at 512 bits, `4` the later exact-match layers at 512 bits, `16` the first layer's table entries looked up row by row instead of gathered, `256` the hit-row scan over 32 rows at AVX2, `512` the Kadane scans over 16 segments at AVX2; `0` the 128-bit filter. Other bits, and `16` without `2`, are reported and have no effect. The 512-bit bits need AVX-512BW, VL, DQ, VBMI and VBMI2 and the avx512bw tier (not under `BWAMEM3_FORCE_TIER=avx2` or a lower tier; a value the dispatcher ignores keeps them), and are dropped elsewhere. Unset, it is `768` on every x86 host, plus, only on the models the 512-bit stages were measured on, `7` on Intel Sapphire Rapids (gathers) and `19` on AMD Zen 4 (row by row: gathers lose there); every other AVX-512 VBMI2 host (Zen 5, Ice Lake, Rocket Lake, Emerald and Granite Rapids) keeps `768` unless the variable says otherwise. Filter cycles per job (clang 19.1.7), single thread, on 1-in-64 samples of the rescue jobs of a 5.18M-pair EM-seq set of 68 bp reads (`--meth`, genomic scoring) / 5M WGS 150 bp pairs (hg38), against `0`: Zen 3 (AVX2) -4.7% / -6.7%, Zen 4 at forced AVX2 -3.7% / -5.9%, Zen 4 (AVX-512BW) -10.8% / -17.8%, Sapphire Rapids (AVX-512BW) -24.2% / -30.1%. The filter is 8-12% of CPU on those sets (Sapphire Rapids, `-t 16`: 52 of 447 and 43 of 449 CPU-seconds). Every mode returns the same decisions and view, so output does not depend on its value by design; `rescue_prune_eq` rotates its jobs over the modes. |
| `BWA3_RESCUE_PRUNE_STATS=1` | Print, once at exit, how the filter decided (`[RESCUE_PRUNE] wide=… meth_x86=… jobs=… full=… b1=… b2=… rows_in=… rows_kept=… jobs16=… b1_16=… b2_16=… kmer_jobs=… memo_hits=… reused=… probe_full=… filter_s=… kswv_pass0_s=… band_pass0_s=… kswv_pass1_s=… band_pass1_s=… dedup_run=… dedup_skip=… dedup_run_regs=… dedup_skip_regs=… dedup_settled_checks=… dedup_appended=… dedup_checks_with_appended=… dedup_s=… post_rb_builds=… post_rb_probes=… post_rb_drops=… lazy_pending=… lazy_snaps=… lazy_pairs=… lazy_score2=… lazy_s=… lazy_s2_s=… lazy_waste_s=… lazy_snap_s=… lazy_s2_scalar=… window_drops=…`): the x86 filter's wide-stage mask in effect (`BWA3_RESCUE_PRUNE_WIDE` after the host drops what it cannot run; -1 without the x86 filter) and the x86 `--meth` pruning mode the run resolved (`BWA3_RESCUE_PRUNE_METH_X86`; -1 on aarch64 or where no `--meth` run asked), jobs filtered, and of them how many kept the full window, were proven to fail (`b1`) or were narrowed (`b2`), with the window rows before and after, the number of 16-bit rescue jobs and how many of them were proven to fail or narrowed (`b1_16`, `b2_16`, included in `b1` and `b2`), the jobs the SIMD filter decided with K-mers longer than 5 (`kmer_jobs`), the jobs the SIMD filter answered from its repeat memo, the jobs answered from an identical recent job's result instead of being enqueued, the jobs the sampled hit count kept at the full window before the filter ran (`probe_full`, counted in `jobs` and `full` too; `BWA3_RESCUE_PRUNE_PROBE`), and the thread-summed seconds of each rescue stage; how many post-rescue dedups ran and were skipped, how many rescued regions were checked against a settled list (`dedup_settled_checks`), how many of those were appended without a dedup (`dedup_appended`), and how many of the checked regions, appended or not, met a list already holding appended regions (`dedup_checks_with_appended`); how many sorted mate-position copies were built after a rescue changed the mate's list, how many skip sets they answered, and how many were discarded after a dedup dropped a region (`BWA3_RESCUE_POST_RB_INDEX`); how many rescued regions were inserted with `score2` pending, how many pairs held one at emit and paid a snapshot (`lazy_snaps`), how many of those read one and were redone (`lazy_pairs`), how many `score2` values were computed (inline or for those pairs) and how many of them one job at a time (`lazy_s2_scalar`: by antidiagonals on aarch64, with `ksw_align2` on x86 or where an N is present), and the thread-summed seconds of the flush (`lazy_s`), of computing the values (`lazy_s2_s`), of the first emits a redo discarded (`lazy_waste_s`) and of the snapshots (`lazy_snap_s`) (`BWA3_RESCUE_LAZY`, `BWA3_RESCUE_LAZY_INLINE`); how many over-cap rescue candidates pass the post-pass same-contig and minimum-length guard (`window_drops`): the cap precedes `--rescue-skip`'s pre-SW decline check, so this is not necessarily the number of avoided Smith-Waterman calls; and how the banded DP resolved (`[RESCUE_BAND] banded_parents=… …`); the 16-bit decisions (`b1_16`, `b2_16`): [#542](https://github.com/fg-labs/bwa-mem3/pull/542), `kmer_jobs`: [#548](https://github.com/fg-labs/bwa-mem3/pull/548). Measurement only; output is unchanged. |
| `BWA3_RESCUE_DEDUP_SKIP=0` | Run every post-rescue dedup in full instead of skipping one proven to be a no-op or appending a rescued region without one where that is provably exact. Default on. It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_SKIP_REUSE=0` | Scan the mate's region list for every rescue anchor, before and after the rescue kernels, instead of reusing the skip set computed before them or answering a long list from a sorted copy. Default on. It only chooses between exact paths, so output is meant to be the same either way. Verified identical (SAM md5 without `@PG`) on and off on a 1M-pair WGS slice (HG002, hg38) on arm64 macOS (NEON), and on a 5M-pair WGS slice (HG00096, hg38) on Graviton4 (NEON) and Zen4 (AVX-512BW tier); `rescue_prune_identity.sh` runs it off in its reference leg. ([#607](https://github.com/fg-labs/bwa-mem3/pull/607)) |
| `BWA3_RESCUE_POST_RB_INDEX=0` | Once a rescue has changed the mate's region list, scan the list for each later rescue anchor instead of answering it from a sorted copy of the list's start positions, kept up to date across the rescues (built when 16 or more anchors remain against 64 or more mate regions; requires `BWA3_RESCUE_SKIP_REUSE=1`, the default). Default on. It only chooses between exact paths, so output is the same either way by design. Verified identical (SAM md5 without `@PG`) on a 5M-pair WGS slice (HG00096, hg38) on Graviton4 (NEON) and Zen4 (AVX-512BW and forced AVX2 tiers); `rescue_prune_identity.sh` runs it off in its reference leg. |
| `BWA3_RESCUE_REG_INDEX=0` | When a rescued region is checked against a settled mate list (to append it without a dedup), scan the list for the regions it overlaps instead of answering from an index of the list sorted by end position (built from the second check on a list of 32 or more regions). Default on. It only chooses between exact paths, so output is the same either way by design. `rescue_prune_identity.sh` runs it off in its reference leg. |
| `BWA3_RESCUE_REPEAT=0` | Enqueue every rescue job instead of answering one that repeats one of the thread's last eight filtered jobs byte for byte (the same mate against an identical window) from that job's result. Default on. It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_BAND=0` | Run every narrowed job through the rescue kernel on its whole hull instead of banded (and the hit gate back to 400). Default on where banding runs. |
| `BWA3_RESCUE_BAND_COST=<pct>` | Band a narrowed job only when its band cells cost less than `pct` % of the hull's (default 100 on aarch64 and 60 on x86, AVX-512BW included). On x86, 60 replaced 85 at the AVX2 tier and 0 (no pass-0 banding) at AVX-512BW. Measured with clang 19 on a 5M-pair WGS slice (HG00096, hg38), `-t 16`, CPU = user + sys, interleaved on the same host: banding at AVX-512BW cut 3.0% on Zen 4 against 0 (with lazy score2), and against 85 (6 reps, 8 on Zen 4) 60 was -0.44% on Sapphire Rapids at AVX-512BW, -0.22% forced to AVX2, -0.2 to -0.3% on Zen 3 and level on Zen 4 at both tiers, while 100 and 120 were worse on every host and tier. It only chooses between exact paths, so output does not depend on its value by design. ([#863](https://github.com/fg-labs/bwa-mem3/pull/863)) |
| `BWA3_RESCUE_BAND_R2=0` | Run the rare second round (a first round that cannot prove its result final) through the rescue kernel on the hull instead of banded. It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_BAND_P1=<n>` | Which second-pass (start recovery) jobs run banded: `0` none, `1` only jobs banded in the first pass, `2` (default) every eligible 8-bit job; values above 2 act as 2. It only chooses between exact paths, so output does not depend on its value by design. |
| `BWA3_RESCUE_BAND_P1_COST=<pct>` | Band a second-pass job only when its band's per-row cells cost less than `pct` % of the full pass's (default 130). It only chooses between exact paths, so output does not depend on its value by design. |
| `BWA3_RESCUE_BAND_TIGHT=<n>` | Threshold offset of the first-round band for a lone near-perfect primary (default 8; 0 disables). It only chooses between exact paths, so output does not depend on its value by design. |
| `BWA3_RESCUE_BAND_SINGLE=0` | On aarch64, run a narrowed job the band plan declines, and an 8-bit job left on its whole window with no N in the window or the mate, a window of at most 32,513 rows and a band of at most 65,280 diagonals, through the rescue kernel instead of as one band of every cell on the band kernel (with `BWA3_RESCUE_LAZY` on, overlapping whole windows of one mate align their shared rows once). Default on; it applies only to those jobs, and only to plain runs: under `--meth`, and on x86, they always use the rescue kernel. It only chooses between exact paths, so output is the same either way by design. Gate: `rescue_prune_identity.sh` ([#863](https://github.com/fg-labs/bwa-mem3/pull/863), [#1075](https://github.com/fg-labs/bwa-mem3/pull/1075)) |
| `BWA3_RESCUE_LAZY=0` | Compute every banded rescue parent's suboptimal score (`score2`) during the rescue, instead of running a parent's first band round at its ungapped floor (where that floor clears the rescue threshold) and leaving `score2` pending until the SAM emit reads it (where it is computed one job at a time, by antidiagonals on aarch64 and with `ksw_align2` on x86 or where an N is present; see `BWA3_RESCUE_LAZY_INLINE`). It also turns off taking a parent's result from the ungapped floor when a single diagonal reaches it and, on aarch64, leaving `score2` pending for jobs run as one band and sharing the rows of overlapping whole windows. Default on, except under `--meth` and under `--alt-project` while its developer trace (`BWAMEM3_ALT_PROJECT_TRACE`) is set, where it is always off. It only chooses between exact paths, so output is the same either way by design. `rescue_lazy_identity.sh` compares it with `BWA3_RESCUE_LAZY=0` byte for byte, and `rescue_prune_identity.sh` runs it off in its reference leg. ([#1075](https://github.com/fg-labs/bwa-mem3/pull/1075)) |
| `BWA3_RESCUE_LAZY_INLINE=0` | With `BWA3_RESCUE_LAZY` on, instead of computing a pending `score2` where the emit first reads it, snapshot each pair holding one, and redo a pair whose emit read one (pairing and emit again) at the end of the chunk, once the values it read are computed. Default on (inline). Both compute the value the eager path computes, so output is the same either way by design. `rescue_lazy_identity.sh` compares both with `BWA3_RESCUE_LAZY=0` byte for byte. |
| `BWA3_RESCUE_LAZY_SCALAR=N` | With `BWA3_RESCUE_LAZY` on and `BWA3_RESCUE_LAZY_INLINE=0`, a flush of fewer than N pending `score2` jobs scores each job on its own, as an inline read does, instead of running them as one batched-kernel lane group, which costs the same however few jobs it holds. Default 8; 0 always uses the batched kernel. At every scoring lazy `score2` runs at, an insertion gap open of 0 included, the batched kernel reproduces `ksw_align2` field for field, so output is the same at any value by design. `rescue_lazy_identity.sh` compares 0 and a value above any flush size with `BWA3_RESCUE_LAZY=0` byte for byte. |
| `BWA3_RESCUE_FSCAN=0` | Use the original rescue cells instead of the 11-op cell, in the rescue kernels and in the banded DP. A value starting with `0` turns it off and anything else leaves it on; it is not reported. It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_BAND_KERNEL=<n>` | Which banded-DP kernel runs while `BWA3_RESCUE_FSCAN` is on: `0` the original cell, `1` the fused cell one row at a time, `2` (default) the fused cell two rows at a time; values above 2 act as 2. It only chooses between exact paths, so output does not depend on its value by design. |
| `BWA3_RESCUE_USQADD=0` | In the NEON 8-bit rescue kernel and the AVX2 and AVX-512BW 8-bit FScan bodies, use the biased add / subtract pair per cell instead of one saturating add (on x86, of the signed H - 128 domain, which runs only when the open-plus-extend sum is at most 127; AVX2: [#542](https://github.com/fg-labs/bwa-mem3/pull/542), AVX-512BW: [#546](https://github.com/fg-labs/bwa-mem3/pull/546)). It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_ROWPAIR=0\|1` | Sweep one target row at a time (`0`) or two (`1`) in the NEON rescue kernels (8- and 16-bit) and the AVX2 and AVX-512BW 8-bit FScan bodies. The default is two rows on NEON and in the AVX-512BW kernel. In the AVX2 8-bit kernel it depends on the CPU: on for AMD, and on Intel only for a reference of at least 100 Mbp (the loaded index's length); at the AVX-512BW tier the small calls run on the AVX2 kernel (`BWA3_RESCUE_KSWV_NARROW`) take that default too. Measured with clang 19 on a 5M-pair WGS slice (HG00096, hg38) and chr21, `-t 16`, CPU = user + sys: on AMD (Zen 3, and Zen 4 forced to AVX2) two rows cut 0.4–0.6% on the 5M pairs and were neutral on chr21; on Intel at the AVX2 tier (Sapphire Rapids) they cost chr21 paired-end reads 0.4–0.8% but cut hg38 paired-end reads 0.8% (every rep), chr1 2.4% and chr1–4 1.0%. A set value is read as the other on/off knobs are, on every kernel: off if it starts with `0`, else on; unset or empty keeps the default. It only chooses between exact paths, so output is the same either way by design. ([#863](https://github.com/fg-labs/bwa-mem3/pull/863)) |
| `BWA3_RESCUE_KSWV_NARROW=0` | At the AVX-512BW tier, run every rescue-kernel call on the AVX-512BW kernel, instead of sending a call of at most 32 8-bit or 16 16-bit pairs (one AVX2 lane group) to the AVX2 kernel. Default on, on every CPU at that tier. After pruning and banding a pass-0 call holds few jobs, and the AVX-512BW kernel computes every row in all 64 lanes. Two kinds of 16-bit call stay on the AVX-512BW kernel at any size, because the AVX2 kernel can score them differently: a call that mixes pairs with and without a stop target (the AVX2 kernel ends the call when the pairs with one are done; the aligner never makes such a call), and gap costs outside the nonnegative 16-bit bound: every open and extend must be non-negative, and open plus twice the extend must be at most 32767 for both gap types. Earlier measurements, on Zen 4 (EPYC 9R14, AVX-512BW, clang 19, 3 reps, `-t 16`): chr21 real paired-end reads -2.0% CPU (rescue kernel 6.7 to 4.9 s), chr21 simulated -0.8%, the 5M-pair WGS slice -0.6%. A later rerun on Sapphire Rapids (AVX-512BW, clang 19, the 5M-pair WGS slice, paired-end) did not reproduce a separate gain: against the same base, CPU was -14.12±0.05% with the knob on and -14.23±0.11% with it off; not measured separately on Zen 5. Both kernels produce identical results on every call they share, so output is the same either way by design. Gates: `test_kswv_tier_agreement.cpp` (AVX-512BW only), `test_kswv_small_narrow.cpp` (the routing). ([#863](https://github.com/fg-labs/bwa-mem3/pull/863)) |
| `BWA3_RESCUE_ADDC=0` | In the NEON and AVX2 8-bit rescue kernels (at the AVX-512BW tier, the small calls `BWA3_RESCUE_KSWV_NARROW` sends to the AVX2 kernel), score a `--meth` matrix with the table lookup plus the converted-cell compare and blend instead of the additive code (one add and one lookup per cell). Default on on every CPU, for 5-code matrices: a `--meth-context cpg` run's seven-code matrix has no additive code and always takes the blend; the identity checks' reference runs turn it off so that they compare whole runs against the blend. A value starting with `0` turns it off and anything else leaves it on. It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_ADDC512=<n>` | In the AVX-512BW 8-bit rescue kernel, score a `--meth` 5-code matrix with the additive code (one add and one lookup per cell, as the NEON and AVX2 8-bit kernels do by default, `BWA3_RESCUE_ADDC`) instead of the table lookup plus the converted-cell compare and blend. Unset, the default depends on the CPU: on for AMD Zen 4 and Zen 5, off on every other CPU (Intel, and AMD models not measured). Measured with clang 19.1.7, `--meth` paired-end reads at `-t 16`, CPU = user + sys, against the same build with the AVX-512BW kernel on the compare and blend: on Zen 4 (EPYC 9R14) -2.3% on chr21 EM-seq pairs and -2.9% on a 5M-pair EM-seq hg38 slice (8 reps); on Sapphire Rapids (Xeon 8488C), with the code forced on, +2.3% and +0.9% (6 reps). On Zen 5 (EPYC 9R45, AVX-512BW tier) it was measured as part of the whole change that introduced it, with the code on, against the parent (CPU -1.14% on 5M WGS pairs and -6.05% on 5M EM-seq pairs, hg38, 6 reps), not on its own. Zen 3 has no AVX-512. On any host, `0` forces the compare and blend and `1` forces the additive code. It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_LAZYQE=0` | In the NEON two-row sweep, find each row's query end inline instead of after the row. It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_PADCOLS=0` | In the NEON 8-bit rescue kernel and the AVX2 and AVX-512BW 8-bit signed-domain FScan bodies (with `BWA3_RESCUE_FSCAN` and `BWA3_RESCUE_USQADD` on; otherwise it has no effect), gather the substitution score in a lane group's all-pad query columns too, instead of taking the diagonal as is where that score is provably 0. It only chooses between exact paths, so output is the same either way by design. ([#863](https://github.com/fg-labs/bwa-mem3/pull/863)) |
| `BWA3_RESCUE_QE_REVSCAN=0` | In the rescue kernels' lazy query-end rescan (NEON 8- and 16-bit, AVX-512BW 8-bit, AVX2 8- and 16-bit), scan a block's columns first to last with a found mask instead of last to first. It only chooses between exact paths, so output is the same either way by design. ([#863](https://github.com/fg-labs/bwa-mem3/pull/863)) |
| `BWA3_RESCUE_SCORE2_BITS=0` | In the 8-bit rescue kernels (NEON, AVX2, AVX-512BW), walk every row in the suboptimal-score (`score2`) scan instead of only the rows at or above the rescue threshold ([#606](https://github.com/fg-labs/bwa-mem3/pull/606)). It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_BAND_512=<pct>` | At the AVX-512BW tier with `BWA3_RESCUE_FSCAN` on and kernel 2 selected (`BWA3_RESCUE_BAND_KERNEL=2`, the default; values above 2 also select 2), run the next 64 banded rescue jobs as one 64-lane group only when 100 times its cells is at most `pct` times the cells of the two 32-lane groups it replaces (`0` always runs 32-lane groups, the AVX2 kernel). Kernels 0 and 1 always run at 32 lanes, regardless of this gate. The default depends on the CPU: 82 on Zen 5 and Intel, 0 on AMD Zen 4 (family 0x19), which runs each 512-bit operation as two 256-bit halves. Timed alone on generated band groups (the kernel without the aligner), the 64-lane kernel computes 1.64x the AVX2 kernel's lane cells per second on Zen 5, 1.13x on Sapphire Rapids and 1.23x on Zen 4. On a 5M-pair WGS slice (HG00096, hg38, 16 threads, clang 19, 5 reps) the default cut the banded rescue stage's CPU time 7% on Zen 5 and 4% on Sapphire Rapids, with whole-run wall time unchanged within noise; on Zen 4 it saved nothing at gates 82 or 61. It only chooses between exact paths, so output does not depend on its value by design. ([#863](https://github.com/fg-labs/bwa-mem3/pull/863)) |
| `BWA3_RESCUE_BAND_SHIFT=0` | Turn off the per-lane band shift that aligns the query offsets of the 16 bands in a vector. It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_BAND_P1_EXACT=0` | Group pass-1 (start-recovery) band jobs into vectors by width class, as pass 0 does, instead of by exact band width. Default on. It only chooses between exact paths, so output is the same either way by design. |
| `BWA3_RESCUE_BAND_METH=<n>` | Under `--meth`, where the banded DP runs (with each hypothesis's matrix): `0` never; `1` both passes everywhere except on top of converted-copy pruning (EM-seq); `3` as `1`, with the second pass banded on top of converted-copy pruning too; `2` always; values above 3 act as 2. Default `1` on aarch64 and `3` on x86, where the second pass's band pays on top of EM-seq pruning as well (`BWA3_RESCUE_PRUNE_METH_X86=1`). It only chooses between exact paths, so output does not depend on its value by design. ([#546](https://github.com/fg-labs/bwa-mem3/pull/546)) |
| `BWA3_RESCUE_METH_SORT_SKIP=0` | On x86, in a `--meth` run whose rescue jobs are length-sorted at all (one that prunes, or runs `--rescue-kmer`), length-sort every strand group (OT / OB), as aarch64 does, instead of scoring a group in which no window was narrowed in enqueue order (the default, where the sort has nothing to group: nearly every group on 150 bp EM-seq mates). aarch64 ignores it. It only orders the jobs, and each result is keyed by its job, so output does not depend on its value by design; `rescue_prune_meth_identity.sh` compares it with the reference. |
| `BWA3_XBATCH_SAM=<n>` | Blocks of reads per paired-end SAM work item, 1 to 8, when the SAM pass is a pass of its own; a chunk whose SAM output is fused into the align pass (single-end reads, and paired-end reads given a fixed insert size with `-I` when whole-read memoization and its verification are inactive) uses the align item (`BWA3_XBATCH_EXT`) and ignores it (default 4 on x86, whose blocks are 512 reads; 1 on arm64, whose blocks are already 1024 reads and where larger items cost wall time through coarser load balance, except 4 on aarch64 Linux for paired-end reads against a reference shorter than 150 Mbp outside `--meth`; see `BWA3_XBATCH_EXT`). A larger item lets its mate rescue pool the rescue jobs of several blocks into one batched rescue-kernel run (see `BWA3_RESCUE_ROUND_JOBS`). Any other value is an error only when a separate paired-end SAM pass needs the knob. Ordinary paired input without `-I` is validated before output or alignment. For smart pairing (`-p`), and for whole-read memoization or its verification under `-I`, validation waits until a separate paired-end SAM pass actually runs. Single-end and fused `-I` runs never parse it ([#857](https://github.com/fg-labs/bwa-mem3/pull/857)). Output does not depend on it by design: every pair's result is independent of which pairs share an item; `test/regression/xbatch_identity.sh` compares 2, 4 and 8 blocks with 1 byte for byte. Measured at the x86 default against one block per item (clang 19, `--compat=bwa-mem2`, 5–8 interleaved runs, medians, output identical on every run): on chr21 real paired-end reads 0.6–2.7% less CPU on Zen 3, Zen 4, Zen 5 and Sapphire Rapids (AVX-512BW and forced AVX2), for 0.03–0.14 GB more peak memory, which is SAM output a larger item holds until it can be written; on the hg38 5M paired-end and single-end slices and on simulated chr21 reads within run-to-run noise (−1.7 to +1.2% CPU). |
| `BWA3_RESCUE_LONG_STAGE_MB=<n>` | A mate-rescue window of 32,768 to 65,535 rows (from a wide insert-size bound, as in [#810](https://github.com/fg-labs/bwa-mem3/issues/810), or a long mate) that the batched rescue kernels may score (see [Correctness fixes](correctness.md#mate-rescue-lost-hits-in-a-lane-group-with-a-window-longer-than-32767-rows-810)) runs on them while the current rescue round has staged less than `n` MiB of rescue windows, counting this one, and on the scalar `ksw_align2` otherwise; a longer window always runs on the scalar path. Each thread stages its own rounds, so at most about `n` MiB per thread holds long windows (about `n` x `-t` in all). Default 1023, the most allowed (a larger value acts as 1023): the staging buffer is addressed by 32-bit offsets and grows on demand to just under 2 GiB (2^31 - 1 bytes), so with long windows at the budget the round's other windows still have more than 1 GiB, more than the whole round had (1 GiB) before long windows were staged. `0` sends every long window to the scalar path. A batched long window is copied into the staging buffer and the scalar one is not, so a lower budget trades CPU for memory on inputs with many long windows: on a dense 33,458-read slice of the #810 input (Apple M1 Max, NEON, clang 19, `-t 10`) 0, 64 and 1023 gave 166, 109 and 65 CPU-s at 13.6, 14.9 and 18.5 GB peak RSS; not measured on x86. Inputs whose windows stay under 32,768 rows are unaffected. A long window goes to the kernels only where they give `ksw_align2`'s result (not where a 16-bit score can saturate or insertion/deletion costs overflow the selected byte or word gap representation, not under `--rescue-kmer` narrowing), at any insertion gap open (at `-O x,0` too since [#896](https://github.com/fg-labs/bwa-mem3/issues/896) (PR [#898](https://github.com/fg-labs/bwa-mem3/pull/898)), once [#886](https://github.com/fg-labs/bwa-mem3/pull/886) made `ksw_align2` exact there); so output is the same at any value by design; `test/regression/rescue_long_window.sh` compares 0 and a budget that fills part-way with the default byte for byte, at default scoring, at `-O x,0` and under `--rescue-kmer`. |
| `BWA3_RESCUE_ROUND_JOBS=<n>` | Within a paired-end SAM work item of several blocks, the mate rescue runs in rounds of consecutive whole blocks, and a round closes at a block boundary once it holds `n` rescue jobs (default 256), so blocks are merged only while they hold few jobs. `0` makes the whole item one round. A malformed or negative value is reported (`ERROR: BWA3_RESCUE_ROUND_JOBS="…" is not a non-negative integer; using 256.`) and takes the default. Output does not depend on it by design; `test/regression/xbatch_identity.sh` checks both extremes. |
| `BWA3_RESCUE_ROUND_STATS=1` | Print, once at exit, the rescue-round counters (`[rescue-rounds] rounds=… pairs=… jobs=… ref_bytes=… jobs/round=… bytes/round=… max_bytes=…`). Measurement only; output is unchanged. |
| `BWA3_XBATCH_EXT=<n>` | Blocks of reads per align work item, 1 to 8 (default 4 on x86, whose blocks are 512 reads, except 1 on AMD Zen 3 other than for paired-end reads against a reference shorter than 1 Gbp; 1 on arm64, whose blocks are already 1024 reads, except 4 on aarch64 Linux for paired-end reads against a reference shorter than 150 Mbp outside `--meth`, with 4 blocks per paired-end SAM item too (`BWA3_XBATCH_SAM`)). Each block is seeded and chained on its own, as a one-block item is, and the extension then runs over several blocks at once (see `BWA3_EXT_ROUND_SEEDS`), so each banded-SW kernel call gets the extension jobs of several blocks. Any other value is an error. Output does not depend on it by design: every read's result is independent of which reads share an item; `test/regression/xbatch_identity.sh` compares 2, 4 and 8 blocks with 1 byte for byte. Measured at the x86 defaults against one block per item (clang 19, 4 runs each; CPU is user+sys): on chr21 real paired-end reads at `-t 8`, 5.1% less CPU on Zen 4 (3.7% on its AVX2 tier), 4.8% on Zen 5 and 4.8% on Sapphire Rapids, wall time likewise; on a 5M-read WGS slice (HG00096, hg38) at `-t 16`, CPU within 0.5% paired-end and from 1.7% less to 0.1% more single-end, wall within 0.7%, and peak RSS up by at most 0.2 GB (1.5%). On Zen 3, 4 blocks cut 3.7% of CPU on the chr21 reads but cost 0.7% (paired-end) and 1.3% (single-end) on the WGS slice, so Zen 3 keeps one block except for paired-end reads against a reference shorter than 1 Gbp, where pooling measured 3.4% less CPU and 3.7% less wall on chr21 paired-end reads, against about 0.25% more wall at equal CPU on hg38 paired-end reads and 1.5% more wall on hg38 single-end reads. On Graviton 4 (6 interleaved runs each, against one block per align and SAM item, output identical), 4 blocks per align item and per SAM item together cut wall time 2.9% and CPU 3.4% on chr21 real paired-end reads at `-t 8`, for 0.2 GB more peak memory, but cost wall time from about 250 Mbp up: +0.5% on hg38 chr1 (249 Mbp) and +0.7% on hg38 chr1-4 (880 Mbp) paired-end reads at `-t 16` (CPU 0.6% lower), and +1.5% on the hg38 WGS slice paired-end; hence the 150 Mbp limit. |
| `BWA3_BATCH_PURGE=<n>` | Return freed heap pages to the operating system after every `n`th batch (default 2 on aarch64 Linux for paired-end reads against a reference shorter than 150 Mbp outside `--meth`, where `BWA3_XBATCH_EXT` pools 4 blocks per item; otherwise 0, never, the `mem` default). The larger items spread the same live data over more of mimalloc's memory, which `mem` otherwise never returns: on Graviton 4 chr21 pairs, peak RSS within 5% of one block per item (real `-t 8` 1.70 vs 1.66 GB, 1.82 without purging; simulated 2.00 vs 1.92, 2.28 without) for 84–91% of the pooling's CPU saving on real pairs. `1` purges every batch (lower RSS, more system time). The default needs pooled items: an explicit `BWA3_XBATCH_EXT=1` turns it off. An explicit `MIMALLOC_PURGE_DELAY` (or `MIMALLOC_RESET_DELAY`) turns it off; a nonzero value that is not applied says so on stderr. Any value that is not a non-negative integer (digits only) is an error. Output does not depend on it; `test/regression/mimalloc_purge_delay.sh` compares the SAM with and without it. See [the allocator page](../user-guide/allocator.md). |
| `BWA3_EXT_ROUND_SEEDS=<n>` | Within an align work item of several blocks (`BWA3_XBATCH_EXT`), the extension runs in rounds of consecutive whole blocks, and a round closes at a block boundary once its chains hold `n` seeds (default 8000), so blocks are extended together only while they hold few seeds; this bounds the extension's per-thread memory, which grows with the seeds extended together. `0` extends the whole item as one round: on the WGS slice above that costs 0.4 to 0.6 GB of peak RSS at `-t 16` for no CPU gain. Any value that is not a non-negative integer is an error. Output does not depend on it by design; `test/regression/xbatch_identity.sh` checks one block per round and one round per item against one block per item. |
| `BWA3_XBATCH_STATS=1` | Print one line on stderr for every align work item of more than one block (`[xbatch] align item of … reads in … blocks, … rounds`). Measurement and test only; output is unchanged. |
| `BWA3_SE_GUIDED=<n>`, `BWA3_SE_GUIDED_MIN=<n>`, `BWA3_SE_GUIDED_DIV=<n>` | The single-end align pass (align and SAM fused) cuts each batch into a guided item layout: each item is the reads left divided by `DIV` times the thread count, clamped between the full align item and `MIN` reads, so the bulk of a batch keeps full items and the items that start near its end are small, which shortens the wait at the pass barrier when a run of expensive reads lands in a late item. Defaults: on, `DIV` 4, `MIN` 128 reads on x86 and 256 on arm64; `BWA3_SE_GUIDED=0` (or `MIN` below 2, or `DIV` 0) restores the fixed layout of full items; any other value of `BWA3_SE_GUIDED` keeps the guided one. Paired-end reads are unaffected. Output does not depend on it by design: a single-end read's records depend on no other read; `test/regression/xbatch_identity.sh` compares the fixed layout with the default and with a 2-read floor. Each value must be a non-negative integer of at most 2147483647; anything else (a sign, other characters) is reported on stderr and the default used. Measured against the fixed layout (clang 19, 6–8 interleaved runs, medians, SAM identical, `-t 16`): on 1M long single-end reads (53–1040 bp, hg38) 17.8% less wall on Zen 4 for 1.0% more CPU, 10.9% less wall on Sapphire Rapids for 2.6% more CPU and 1.5% less wall on Zen 3 at equal CPU; on Graviton 4 at the shipped `DIV` 4 and `MIN` 256, 13.8% less wall for 0.8% more cycles, and on the hg38 5M single-end slice 0.5% less wall for 0.1% more cycles; at `DIV` 8 the 5M single-end slice cost 0.3–0.45% more cycles on Graviton 4. On x86 the hg38 5M slices were within run-to-run noise (−1.4 to +0.4% wall, −0.2 to +0.3% CPU). |

Every integer knob above (`=<n>` or `=<pct>`) takes a non-negative decimal integer of at most 2147483647, with no sign or surrounding whitespace. An unset or empty knob silently takes the default; any other invalid value is reported to stderr and the default used, except for the knobs whose row says a bad value is an error, which exit instead. The on/off knobs (`=0`) are off for any value starting with `0` and on otherwise.

The byte-identity above was measured at the default knob values. Beyond the defaults, CI tests only these values, on generated inputs. On aarch64 (NEON): `BWA3_RESCUE_BAND=0`, `BWA3_RESCUE_BAND_COST=100000000` (the cost gate forced open), `BWA3_RESCUE_BAND_COST=1`, `BWA3_RESCUE_BAND_SINGLE=0` and `BWA3_RESCUE_PRUNE_MAX_HITS=1` against the full-window reference (`BWA3_RESCUE_PRUNE=0 BWA3_RESCUE_BAND=0`) on a generated paired-end fixture at `-t 1` and `-t 4`, and `BWA3_RESCUE_BAND_COST=100000000` on generated rescue jobs checked field by field, alone and with each of `BWA3_RESCUE_PRUNE_MAX_HITS=100000`, `BWA3_RESCUE_BAND_SHIFT=0`, `BWA3_RESCUE_BAND_P1_EXACT=0`, `BWA3_RESCUE_BAND_KERNEL=1` and `BWA3_RESCUE_FSCAN=0`, plus one-band routing on those jobs at the default cost gate and at `BWA3_RESCUE_BAND_COST=1`. On x86: `BWA3_RESCUE_ROWPAIR=0` and `=1` in the AVX2 and AVX-512BW rescue kernels' unit tests, `BWA3_RESCUE_ROWPAIR=1` end to end in `rescue_prune_identity.sh`'s forced-tier legs, and, at the AVX-512BW tier where the runner has it, `BWA3_RESCUE_BAND_512=100000000` (the 64-lane band group forced on) on the generated rescue jobs. On aarch64 and x86 (AVX2): `BWA3_RESCUE_FSCAN=0` against the default in the rescue kernels' unit tests, field by field, and `BWA3_RESCUE_PRUNE_KMAX` at 3, 5 and 99 against the full-window reference at `-B 6` on the generated fixture. Other values are exact by construction but untested.

---

## Full change list

The sections above narrate the load-bearing performance PRs. For the exhaustive
list, the [merged PR list](https://github.com/fg-labs/bwa-mem3/pulls?q=is%3Apr+is%3Amerged+base%3Amain)
(filter on `perf:`) and `git log master..main` are the source of truth; any
performance change that was proposed upstream is recorded on the
[Fork changes vs. upstream](../reference/pr-catalog.md) page.

## Open / in progress

Not yet merged to `main`:

| Item | Stage | Mechanism | bwa-mem3 PR |
|------|-------|-----------|-------------|
| AVX2 8-bit wrapper prefetch | sw | Adds the missing next-batch ref/query software-prefetch to `smithWatermanBatchWrapper8` — the lone SW wrapper that lacked it (follow-up to #161) | [#163](https://github.com/fg-labs/bwa-mem3/pull/163) |

Several correctness and crash fixes underpin the long-read SW, indexing, and
high-throughput work rather than adding speed themselves: SMEM read positions
widened `int16_t` → `int32_t` to stop a long-read `SIGSEGV`
([#142](https://github.com/fg-labs/bwa-mem3/pull/142), merged); a persistent
`kt_for` worker pool that fixes a multi-chunk `SIGSEGV` under mimalloc v3
([#154](https://github.com/fg-labs/bwa-mem3/pull/154), merged); and `mem_lim`
widened to `int64` to stop an SA-staging buffer overflow on highly repetitive
seeds ([#156](https://github.com/fg-labs/bwa-mem3/pull/156), merged).

---

**See also:**
[Performance → Overview](../performance/overview.md) ·
[Performance → PGO build](../performance/pgo.md) ·
[Correctness fixes](correctness.md) ·
[Build & infrastructure](build-infra.md) ·
[Benchmarks](../performance/benchmarks.md)
