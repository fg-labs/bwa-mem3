# Build

This page describes the recommended build configuration for production use of bwa-mem3.

## Choose the right arch target

The default `make` invocation builds a single multi-tier binary on x86
(or a single NEON binary on arm64). For production clusters where the
CPU family is uniform, you can trim further by building one tier only —
the binary drops the per-tier dispatch table and ships a single kernel
path:

```bash
# Most modern x86-64 servers (Haswell or later):
make arch=avx2

# Intel Cascade Lake / Sapphire Rapids, AWS c7i/m7i:
make arch=avx512bw

# Apple Silicon / AWS Graviton:
make arch=arm64
```

Omit `arch=` if the deployment target is heterogeneous or unknown; the
default `make` produces a single binary that includes every supported
x86 tier and dispatches at runtime via `__builtin_cpu_supports`. Tune
the non-kernel TU compile baseline with `BASELINE_ARCH=` (default
`avx2`) — see
[Single-binary SIMD dispatch (x86)](../developer-guide/launcher.md).

See [SIMD dispatch matrix](../performance/simd-dispatch.md) for the full list
of targets and which kernels each vectorizes.

## Build with clang, not g++ (strongly recommended)

**clang produces a materially faster bwa-mem3 than g++ on every platform we
measure — build with clang unless you have a specific reason not to.** Pass
`CXX=clang++ CC=clang` to `make` (the default `make` uses g++, which builds and
emits a warning nudging you here only when g++ meets the GCC ≥ 15 floor, and
otherwise fails). Use the newest clang available; compiler *version*
matters nearly as much as the vendor.

### x86-64

clang's optimizer handles bwa-mem3's C++ better than g++ on x86 — a consistent
win on every sample and arch, though its size depends on the microarchitecture.
Measured across the benchmark sweep at **v0.6.0** (hg38, 5M read pairs, `-t 16`,
per-arch median of compute-time deltas over wgs / wes / panel / hic / sbx):

| x86 arch | clang vs g++ (compute) |
|---|---:|
| c6a (Zen 3, AVX2) | **~8% faster** (up to ~13% on some samples) |
| c7a (Zen 4, AVX-512) | ~3–4% faster |

The gain is largest on Zen 3 / AVX2 (~8%) and smallest on Zen 4 (~3–4%); the
`--fast` preset shows a similar ~5–10% clang edge. (An earlier single-host
spot-check on a `c6a.8xlarge` suggested ~16%; the release-wide numbers above
are the representative figure.)

### ARM / aarch64

The aarch64 build runs its SIMD through the
[sse2neon](../developer-guide/neon-port.md) translation layer rather than
hand-written intrinsics, so codegen quality depends heavily on the compiler
**and its version**. Measured on AWS Graviton4 (`c8g.4xlarge`, 16 cores), hg38,
5M read pairs, `make arm64`, best-of-3 CPU-seconds:

| Compiler | CPU-seconds | vs gcc 15.2 |
|---|---:|---:|
| gcc 15.2 | 1779 | — |
| clang 22.1 | 1679 | ~6% faster |

Takeaways:

- **clang beats g++ on both ISAs** — ~5–10% on x86 (AVX2) and ~6% on ARM here.
  It's a consistent win on the mainstream deployment target, so clang is the
  recommended production compiler across the board.
- **Compiler *version* matters too.** On ARM a larger ~18% clang-over-gcc gap
  has been reported against an older gcc (~13); against a modern gcc (15.2) it
  narrows to ~6% because recent gcc closed much of the NEON gap. Prefer clang,
  but if you must use gcc, use the newest one.

If you build with clang, note the OpenMP runtime changes from `libgomp` to
`libomp` (`llvm-openmp`) — see
[Multi-architecture deployment](multi-arch-deployment.md). Confirm which
compiler a given binary was built with via `bwa-mem3 version`, which now prints
a `Compiler:` line.

### aarch64 core tuning: `ARM_TUNE` and `ARM_CPU`

On Linux aarch64 a plain `make` tunes for Neoverse V2 (`-mtune=neoverse-v2`).
Tuning changes only instruction scheduling and unrolling, not the instruction
set, so the binary still runs on any core the compiler's default target covers.
Whole-aligner wall time against the compiler's default tuning (NEON, clang
19.1.7, `-t 16`, 5M read pairs, hg38, median of 3 interleaved runs; each run
matched the default-tuned build's record count and record MD5, header
excluded):

| Host | WGS 150 bp | WES 76 bp |
|---|---:|---:|
| Graviton4 (Neoverse V2, `m8g.4xlarge`) | -1.4% | -1.0% |
| Graviton3 (Neoverse V1, `m7g.4xlarge`) | -0.7% | -0.2% |

Other cores (Neoverse N1 / Graviton2, Ampere, Cortex-A) were not measured.

- `ARM_TUNE=<cpu>` picks another scheduling model; `ARM_TUNE=` (empty) restores
  the compiler's default. If `CC` or `CXX` does not know the default model (older
  releases, e.g. clang before 16), the build prints a note and uses the compiler's
  default.
- `ARM_CPU=<cpu>` (for example `ARM_CPU=neoverse-v2` or `ARM_CPU=native`) sets
  `-mcpu`, which also targets that core's instruction set. The binary may then
  not run on older cores. It takes precedence over `ARM_TUNE`.
- macOS builds keep the compiler's default tuning.

## Install lld for link-time optimization (Linux)

With clang on Linux, the default `make` links `bwa-mem3` with full link-time optimization when `ld.lld` is installed (`lld` or `lld-19` from apt.llvm.org on Debian/Ubuntu, `lld` on RHEL/Fedora). It measured 1.7% faster on AWS Graviton4 (NEON) and 3.1-3.5% faster on AMD Zen 4 (AVX-512BW), on an hg38 WGS slice (5M pairs at `-t 16`, 200k at `-t 1`) built with clang 19.1.7, with byte-identical output. Without lld the build prints a `NOTE` and links without LTO. `make -s print-BWA_LTO_MODE` shows which mode a build will use; see [Link-Time Optimization](../developer-guide/building.md#link-time-optimization-lto) for the modes, the measurements and the build-time cost.

## Profile-Guided Optimization (PGO)

The default `make` with LLVM clang on Linux builds with the committed PGO profile for its architecture: nothing to do beyond building with clang. Confirm it with `bwa-mem3 version`, which prints `PGO: x86_64-<sha>` (or `aarch64-…`), or `PGO: off` when the build did not use it (GCC, Apple clang, macOS, `PGO=off`, an instrumented `ASAN`/`MSAN`/`COVERAGE` build, a clang older than the profile's, no profile for the target, or `CXXFLAGS` with a profile flag of its own, which reports `PGO: custom` when it applies a profile; see the conditions in [Performance → PGO build](../performance/pgo.md#pgoautoonoff)); `make -s print-BWA_PGO_MODE` shows the resolved mode. The measured gain, the `PGO=` knob, and how to train a profile for one fixed workload are in [Performance → PGO build](../performance/pgo.md).

## mimalloc

mimalloc is compiled in by default (`USE_MIMALLOC=1`). The allocator
improves multi-threaded throughput by reducing lock contention on `malloc`
and `free` hot paths. Run `bwa-mem3 version` to confirm it is active:

```text
bwa-mem3 version
# Expected output includes a line like:
#   mimalloc 3.x.x
```

To build without mimalloc (for example, when using AddressSanitizer or on a
system with a known-incompatible allocator):

```bash
make USE_MIMALLOC=0
```

## Summary

For a production installation, build with clang (and lld on Linux); on Linux the default build then applies LTO and the committed PGO profile (a macOS build gets neither):

```bash
make CXX=clang++ CC=clang
./bwa-mem3 version     # Compiler: clang …, PGO: <arch>-<sha>
```

A pipeline that always runs one workload on one host class can train its own profile instead; see [Performance → PGO build](../performance/pgo.md#training-your-own-profile).

---

**See also:**
[SIMD dispatch matrix](../performance/simd-dispatch.md) ·
[PGO build](../performance/pgo.md) ·
[Memory allocator (mimalloc)](../user-guide/allocator.md) ·
[Building from source](../developer-guide/building.md) ·
[Anti-patterns](anti-patterns.md)
