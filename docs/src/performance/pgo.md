# PGO Build

Profile-Guided Optimization (PGO) is a two-pass compiler technique. In the first pass (`pgo-generate`) the compiler inserts counters into every branch, call site, and loop back-edge. A training workload run against that instrumented binary records how often each path runs. In the second pass the compiler rebuilds every translation unit with those counts, so inlining, branch layout and code placement follow what the program actually does. PGO is meant to leave the output unchanged: it changes how the code is optimized and laid out, not what it computes. The byte-identity checks of the committed profiles cover the workloads and hosts listed under [Measured effect](#measured-effect).

## The default build uses a committed profile

bwa-mem3 ships one clang profile per architecture in `pgo/`:

| File | Used for |
|---|---|
| `pgo/x86_64.profdata` | x86-64 builds: the default multi-tier binary's non-kernel code and all its kernel tiers (trained at the AVX-512BW and AVX2 tiers; see [Untrained kernel tiers](#untrained-kernel-tiers)). A single-tier `arch=` build reads it too: it links the same per-tier kernel objects, so its kernels match the profile, but its non-kernel code matches only with `arch=avx2` (the multi-tier build's baseline); `arch=avx512bw` or `native` compiles that code with other ISA flags, so part of it may lose its counts. That build is not measured |
| `pgo/aarch64.profdata` | Linux arm64 builds |
| `pgo/<arch>.meta` | what each profile was trained from: source commit, compiler, `llvm-profdata` version, tiers, the training manifest's and the profile's sha256 |

A plain `make` with LLVM clang on Linux compiles every C++ translation unit of the binary, the per-tier kernel TUs included, with `-fprofile-use` on the profile for its target, except those listed under [Sources built without the profile](#sources-built-without-the-profile). The compile rules add it after `CXXFLAGS`, so a command-line `CXXFLAGS` does not drop it; a `CXXFLAGS` with a profile flag of its own turns the committed profile off instead (below). `bwa-mem3 version` reports it:

```text
PGO: x86_64-0123456789ab
```

(`<arch>-` and the first 12 hex digits of the profile's sha256), `PGO: off` for a build without one, or `PGO: custom` for a binary built with a profile of your own: `make pgo-use` ([below](#training-your-own-profile)), or a build that passes its own `-fprofile-use`, `-fprofile-instr-use`, `-fprofile-sample-use` or `-fauto-profile` in `CXXFLAGS` or `EXTRA_CXXFLAGS`.

### `PGO=auto|on|off`

| Value | Behaviour |
|---|---|
| `auto` (default) | use the committed profile when the toolchain can; otherwise build without it |
| `on` | use it, and fail at parse time if it cannot be used (clean-only goals never resolve it) |
| `off` | build without it |

`PGO=auto` uses the profile only when every one of these holds:

- the goal builds something (clean-only goals resolve to off);
- not `ASAN=1`, `MSAN=1` or `COVERAGE=1`;
- neither `CXXFLAGS` (command line or environment, as the compile lines expand it, so a flag named through a variable counts) nor `EXTRA_CXXFLAGS` carries a profile flag of its own, in any spelling: `-fprofile-*`, `-fno-profile-*`, `-fcs-profile-*` or `-fauto-profile` (`pgo-generate`, `pgo-use`, a hand-made PGO or sample-profile build); otherwise the committed profile's `-fprofile-use`, which comes later on the compile line, would override it or clash with a sample profile;
- not macOS (the profiles are trained and measured on Linux; `PGO=on` still forces them with an LLVM clang, such as Homebrew's, but not with Apple clang);
- `CXX` is LLVM clang, not GCC or Apple clang (the profiles are clang profiles);
- there is a committed profile for the target architecture (`$(CXX) -dumpmachine`, which sees a `--target=<triple>` or `-target <triple>` in `CXXFLAGS`, from the command line or the environment, or in `EXTRA_CXXFLAGS`);
- a probe compile can read it.

The first five fall back quietly; the last two (a clang build that could not use its profile) print a `NOTE: building without PGO: …` on stderr.

The profiles are written with the oldest supported clang (`CLANG_MIN`, 19). Newer clangs read an older profile; an older clang cannot read a newer one, which is why the profile must not be written with a newer `llvm-profdata`. The committed profiles were trained and measured with clang 19.1.7. A newer clang reads them, but its IR differs, so it may match fewer functions to their counts; `make pgo-check` shows how many it drops.

### Packaged builds and other compilers

The committed profiles are what make PGO the default for a build from source: a build needs no training workload, reference or reads, only the checkout. In particular:

- **Bioconda and other recipes that run `make`.** A Linux package built from the source tarball of a release that ships the committed profiles, with LLVM clang 19 or newer (the Bioconda recipe uses clang 19), resolves `PGO=auto` to on and carries the committed profile for its architecture (`bwa-mem3 version` prints `PGO: x86_64-…` or `PGO: aarch64-…`). The macOS packages build without it (`PGO: off`), as does a recipe built with GCC. A recipe does nothing extra; `PGO=off` opts out.
- **A compiler that cannot read the profile.** The profile is an LLVM profile. GCC and Apple clang never try it. An LLVM clang older than the one that wrote it cannot read it: the probe compile fails, and `PGO=auto` builds without the profile and prints a `NOTE: building without PGO: …` instead of failing. A newer clang reads it, but matches only the functions whose IR it still recognizes; the rest are compiled without counts, which changes how they are optimized, not what they are meant to compute.
- **The multi-tier x86 binary.** One profile covers the whole binary: the non-kernel code and every kernel tier, each tier's copy compiled from its own counts. The x86 profile is trained by running every manifest line once at each of the AVX-512BW and AVX2 tiers on an AVX-512BW host, so both shipped tiers are trained; the tiers below the AVX2 floor are not (see [Untrained kernel tiers](#untrained-kernel-tiers)). The aarch64 build has one NEON tier.

`PGO_DIR` (default `pgo`) is the directory of committed profiles the build reads; do not confuse it with `PGO_PROFILE_DIR`, the raw-profile directory of [your own training](#training-your-own-profile).

`make -s print-BWA_PGO_MODE` prints the resolved mode without building.

### Profiles that are older than the source

A profile keeps working as the source changes. For every function whose control flow changed since training, clang drops that function's counts (a "hash mismatch") and compiles it as it would without PGO. The rest of the program keeps the benefit. These warnings are silenced in normal builds; `PGO_WARN=1` shows them for the objects a build recompiles (all of them in a clean build; the flag does not force a rebuild).

`make pgo-check` rebuilds the default binary with the warnings on, lists every function whose profile is stale, and fails when there are more than `PGO_STALE_MAX` (default 0), pointing to [the refresh recipe](#refreshing-the-committed-profiles). It turns on two warnings clang hides by default: the stale profile of a function in a COMDAT (templates and inline functions on ELF), and a function with no profile at all. Only stale functions (of either kind: COMDAT or not) count against the limit. A function that has no profile was added or renamed since training (a hash mismatch can only be reported for a function the profile still names), so pgo-check lists those separately, without failing on them; on x86 the list also holds the unsuffixed kernel objects' functions, which the binary does not link. CI runs it when the release PR is in the merge queue (recognised by its change to `version.txt`), on the commit that will be tagged and before the tag exists, on both profiles (the x86-64 one on the canonical Linux x86-64 row, the aarch64 one on the Linux arm64 row), so a stale profile drops the release PR from the queue. CI skips its jobs on the release PR itself, so run `make pgo-check` before queueing it. The release workflow runs it again on the x86-64 tarball build after the tag exists, where a stale profile would leave the tag without a tarball until a new release; refresh the profiles before the release PR merges.

## Refreshing the committed profiles

The profiles are retrained before a release, not with each change. Between releases a change only costs PGO's gain on the functions it changed, which clang compiles as it would without a profile; the output is not meant to depend on the profile (see [Measured effect](#measured-effect) for what was checked). So `pgo-check` reporting stale functions on a development commit is expected, and is not a reason to retrain there. At a release, CI's `pgo-check` on the release PR's merge-queue run fails on a stale profile of either architecture, so both are refreshed before that PR merges.

A performance A/B between two commits must build both sides with the same profile (the committed one when neither side changes `pgo/`, or one copy named with `PGO_DIR`), or both with `PGO=off`. Otherwise the difference includes how stale each side's profile is, not only the change being measured.

Before a release, refresh both profiles with clang 19 on the commit the release will be cut from (the tip of `main` before the release PR), and merge them before the release PR:

```bash
make pgo-generate CXX=clang++-19 CC=clang-19      # bwa-mem3.pgo-instr: the instrumented default build
export REF=... WGS1=... WGS2=...                   # every data path pgo/train.manifest names
CXX=clang++-19 scripts/pgo-train.sh pgo/train.manifest
make pgo-check CXX=clang++-19 CC=clang-19          # must report 0 stale functions
```

Run it once on an x86-64 host with AVX-512BW (it trains the AVX-512BW and AVX2 tiers; `PGO_TIERS` overrides) and once on a Linux arm64 host, then commit `pgo/<arch>.profdata` and `pgo/<arch>.meta`.

`pgo/train.manifest` is the training set, one `bwa-mem3` argument list per line with data paths taken from the environment. It is a broad mix: whole-genome paired and single-end runs in default and `--compat=bwa-mem2` mode, chr21 real and simulated pairs, an exome slice, a target-capture panel slice, simulated and real (ENCODE WGBS) `--meth` runs, `--bam` at three compression levels, `--fast`, `--compact-occ` and `--low-memory` runs, and `index` builds of chr21 (with its `--low-memory` `.tsa16`) and of GRCh38 chr1–chr6 (the 64-bit suffix-array path). A run line that starts with `@N` has its counts weighted N times in the merge; the `--compact-occ` and `--low-memory` runs are weighted 16, so that their occurrence-lookup and suffix-array paths are laid out as hot rather than drowned by the default layout's counts. Training only what most users run would compile the rest as cold code: a function the training never runs is optimized for size. The WGS, EM-seq, exome and panel categories each keep a held-out slice that the profile is benchmarked on and never trained on (a 5M-pair WGS slice, EM-seq 5M pairs, a second exome slice and a second panel slice). The chr21 benchmarks (real, simulated and simulated `--meth`) run on the chr21 training inputs.

### Untrained kernel tiers

The training runs every manifest line at the AVX-512BW and AVX2 tiers only (`PGO_TIERS`). The SSE4.1, SSE4.2 and AVX kernel copies are compiled with the profile too, but the training never runs them, so their functions have zero counts and are compiled as cold code. Those tiers are below the AVX2 floor, and no alignment runs on them: a `mem` run with `BWAMEM3_FORCE_TIER` set to `sse41`, `sse42` or `avx` exits with status 2 before aligning, and the tier-parity tests leave them out (see [SIMD dispatch](simd-dispatch.md)). They can be neither trained nor timed with `mem`.

### Sources built without the profile

`PGO_EXCLUDE` (default `src/fm_index_writer.cpp`) lists C++ sources compiled without `-fprofile-use`: each source's unsuffixed object and, for a kernel source on x86, its per-tier copies too. Each entry must name a C++ source of the binary as `src/<name>.cpp`; any other entry fails the build rather than being ignored. The index writer measured slower with its training counts than without them. `PGO_EXCLUDE=` profiles every other C++ source (on x86, `src/ksw.o` and `src/sam_encode.o` stay unprofiled, as below).

On x86, `src/ksw.o` and `src/sam_encode.o` are always compiled without the profile, independent of `PGO_EXCLUDE`. They are not part of the multi-tier binary, whose `simd_dispatch.cpp` defines dispatchers under the same function names; the profile's records under those names are the dispatchers', so for these objects every such function would only be a hash mismatch.

## Measured effect

Same-host interleaved A/B of the default build with and without the committed profiles, at the source they were trained at (clang 19.1.7, LTO on in both; 6 repetitions per cell, rotating the build without the profile, its A/A copy and the build with it, after one warm-up run). Median per-repetition change; negative is faster. Workload: GRCh38 at `-t 16 -K 100000000`, the 5M-pair WGS slice (HG00096), which shares no read with the training set: paired-end, read 1 of each pair single-end, and paired-end with `--low-memory`. Output is byte-identical to the build without the profile in every cell, and 12 further workloads were checked for identical output on every host: 200k GRCh38 WGS pairs by default and with `--compat=bwa-mem2`, `--fast`, `--compact-occ` and `--low-memory`; exome and panel slices; chr21 real and simulated pairs, and BAM output; chr21 `--meth`; and WGBS `--meth` on GRCh38.

| Host (tier) | 5M WGS PE, CPU | SE, CPU | PE `--low-memory`, CPU | PE, wall | SE, wall | PE `--low-memory`, wall | A/A, CPU (largest) |
|---|---|---|---|---|---|---|---|
| Graviton4 (NEON) | -0.68% | -1.65% | -0.90% | -0.62% | -1.53% | -0.82% | -0.24% |
| Zen 4 (AVX-512BW) | -2.04% | -2.72% | -1.54% | -2.17% | -2.56% | -1.53% | +0.40% |
| Zen 4 (AVX2 forced) | -1.52% | -1.68% | -1.94% | -1.55% | -1.51% | -1.91% | +0.30% |
| Sapphire Rapids (AVX-512BW) | -0.18% | -0.19% | -0.61% | -0.08% | 0.00% | -0.50% | -0.15% |

Peak RSS is unchanged within the A/A spread (within ±0.3%). The profiles do the most on Zen 4. The Sapphire Rapids row ran on a 16-core host (AWS c7i.8xlarge) at `-t 16`, one thread per core, where the profile is about neutral.

On Sapphire Rapids the effect depends on whether both hyperthreads of each core are busy. The profile removes about 6% of the instructions but lowers IPC, and with one thread per core the core is little bound by its front end (about 11% of slots), so the layout gains are worth little. When two threads share each core, the saved instructions are worth more. On one c7i.8xlarge host, same binaries, 4 repetitions, median CPU change:

| Thread placement (Sapphire Rapids, AVX-512BW) | 5M WGS PE, CPU | SE, CPU |
|---|---|---|
| `-t 16`, one thread per core | +1.10% | +0.62% |
| `-t 16` on 8 cores, both hyperthreads busy | -1.04% | -1.57% |
| `-t 32`, every hyperthread | -0.44% | -1.32% |

So on Sapphire Rapids the profile saves about 0.4-1.6% CPU when `-t` uses every hyperthread, and ranges from -0.2% to +1.1% (two hosts) with one thread per core. Zen 4 and Graviton4 have no hyperthreading in these runs and are unaffected. A tuned profile (lower hot-inlining thresholds, no profile-driven select-to-branch) did not change this.

The table below is from an earlier source and an earlier profile with a broader cell set (clang 19.1.7, LTO on in both builds), kept for its other workloads. Its WGS training reads were drawn from the same downsample as the 5M slice, so about half of the 5M slice's reads were in training, and its 5M WGS cells overstate the held-out gain. Its Sapphire Rapids row ran on an 8-core host (AWS m7i.4xlarge) at `-t 16`, both hyperthreads of every core busy. Median change in CPU time, 6 repetitions, GRCh38 at `-t 16` unless noted: 1M SBX reads (HG002), a read type not in the training set; EM-seq 5M pairs `--meth`, held out; and, on GRCh38 chr21 at `-t 8` (`-t 16` for `--meth`), the real and simulated pairs and the simulated `--meth` pairs that the profile is also trained on.

| Host (tier) | 5M WGS PE | 5M WGS SE | chr21 sim | chr21 real | SBX | EM-seq 5M `--meth` | chr21 sim `--meth` |
|---|---|---|---|---|---|---|---|
| Graviton4 (NEON) | -0.34% | -1.20% | -0.70% | -1.56% | -0.76% | -0.82% | -0.37% |
| Zen 3 (AVX2) | -3.01% | -2.34% | -2.53% | -2.57% | -0.84% | -2.19% | -1.44% |
| Zen 4 (AVX-512BW) | -2.43% | -2.39% | -3.01% | -5.01% | -1.11% | -0.96% | -1.43% |
| Zen 4 (AVX2 forced) | -1.58% | -1.13% | -3.06% | -4.07% | +0.40% | -2.58% | -1.28% |
| Sapphire Rapids (AVX-512BW) | -1.84% | -2.23% | -1.10% | -1.41% | -1.08% | -2.52% | -1.50% |

The one slower cell, SBX on Zen 4 with AVX2 forced (+0.40%), is a small real loss rather than noise: a 12-repetition rerun on a second host of that type gave +0.36% CPU and +0.29% wall, against an A/A of -0.16% CPU. The current profile was not measured on SBX.

With that earlier recipe, before the `--fast` and `--compact-occ` runs, their `@16` weight and the index-writer exclusion were added, a profile without them made `--fast` 5-9% slower, `--compact-occ` 0.3-4.6% slower and `index` up to 14% slower; with them, `--fast` and `--compact-occ` were 0.9-2.5% faster on every host and the chr21 `index` build was within its repetition range. The exome and panel slices were -0.3% to -2.6% CPU on every host.

A profile goes stale as the source changes: one trained 16 commits earlier kept about half of the gain, so the profiles are retrained at each release. Median change in CPU time on the 5M WGS pairs against the build without a profile (clang 19.1.7, 4 repetitions on Graviton4 and 6 on the others), the 16-commit-old profile against one trained at the measured commit: Zen 3 (AVX2) -0.8% against -2.4%, Zen 4 (AVX-512BW) -2.0% against -3.75%, Graviton4 (NEON) -0.55% against -1.24%.

## Training your own profile

For a pipeline that always runs the same workload on the same hardware, a profile trained on that workload can do better than the committed broad mix:

```bash
make pgo-generate CXX=clang++ CC=clang     # bwa-mem3.pgo-instr
./bwa-mem3.pgo-instr mem -t 16 ref.fa R1.fq.gz R2.fq.gz > /dev/null
make pgo-use CXX=clang++ CC=clang          # bwa-mem3.pgo
```

Without `PGO_ARCH` both targets build the default binary: on x86-64 the multi-tier binary with every kernel tier, on arm64 the arm64 build. `PGO_ARCH=<arch>` (the values of `arch=`: `avx2`, `avx512bw`, `native`, …) builds with that `arch=` instead, named `bwa-mem3.pgo-instr.<arch>` and `bwa-mem3.pgo.<arch>`, except `PGO_ARCH=arm64` (the ARM default), whose binaries keep the plain names `bwa-mem3.pgo-instr` and `bwa-mem3.pgo`. On x86-64 `arch=` sets the baseline ISA of the non-kernel code only: the binary still links every kernel tier and picks one at run time. Raw profiles go to `PGO_PROFILE_DIR` (default `pgo_profiles/`, written by absolute path, so the training can run in any directory); `pgo-generate` first removes the clang raw profiles (`*.profraw`, `default.profdata`) a previous instrumented build left there; GCC's `.gcda` files are not removed, so clear the directory with `make pgo-clean` before retraining with GCC.

On x86-64 a training run exercises only the kernel tier the host runs (AVX-512BW on an AVX-512BW host, AVX2 otherwise); the multi-tier binary's other tiers get zero counts and are compiled as cold code, so the binary is fast only on hosts of the training host's tier. To train both shipped tiers, repeat the training run under `BWAMEM3_FORCE_TIER=avx2` on an AVX-512BW host, or use the committed recipe with your own manifest: `scripts/pgo-train.sh -o mydir/x86_64.profdata my.manifest`, then build with `make PGO_DIR=mydir`. `PGO_ARCH=<arch>` does not avoid this: `PGO_ARCH=avx2` sets the build's baseline, not the kernel tier the binary runs, so a profile trained on an AVX2 host leaves the AVX-512BW kernels untrained, and the binary runs them cold on an AVX-512BW host.

`bwa-mem3 version` prints `PGO: custom` for a `pgo-use` binary, and for a build you compile with your own `-fprofile-use` (or another profile flag that applies one) through `EXTRA_CXXFLAGS` or `CXXFLAGS`.

With clang, `pgo-use` first (its `pgo-merge` step, before it removes any object) merges `$(PGO_PROFILE_DIR)/*.profraw` into `$(PGO_PROFILE_DIR)/default.profdata` with `llvm-profdata` (`LLVM_PROFDATA`, else the first of the one `$(CXX)` names, `llvm-profdata-<clang major>` and an unversioned `llvm-profdata` whose `--version` reports the clang's LLVM major; one of another major is skipped). With GCC it reads the `.gcda` files in that directory and adds `-fprofile-correction`. The profile directory goes onto every compile line unquoted, so `pgo-generate` refuses one whose absolute path contains a space (in a checkout path with a space, set `PGO_PROFILE_DIR` to an absolute path without one), and `pgo-use` refuses a `PGO_PROFILE_DIR` that contains one; `pgo-generate`, `pgo-merge` and `pgo-use` all refuse an empty one. `llvm-profdata` is needed only when there are raw profiles to merge, and the merge replaces `default.profdata` only when it succeeds and writes a nonempty profile. The profile flags of `pgo-generate` and `pgo-use` reach every compile and link line of the binary, a command-line `CXXFLAGS` included. `make pgo-clean` removes the profile directory and the PGO binaries; it refuses a `PGO_PROFILE_DIR` that is empty, `/`, `PGO_DIR`, the checkout or a directory holding it (`.`, `..`, …), or a link to any of these.

Run the training on hardware of the class the binary will run on, and with the modes you use (`--meth`, `--bam`, single-end, …): code the training never runs is compiled as cold.

## Relationship to LTO

PGO and LTO compose: the profile is applied when each object is compiled, and the default Linux clang build then links with full LTO. That combination is what the committed profiles are trained and measured with. `LTO=off` builds PGO without LTO.

---

**See also:**
[Performance overview](overview.md) ·
[SIMD dispatch matrix](simd-dispatch.md) ·
[Optimization checklist](../best-practices/optimization-checklist.md) ·
[Best Practices — Build](../best-practices/build.md) ·
[Developer Guide — Building from source](../developer-guide/building.md)
