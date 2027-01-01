# Building from source

This page documents every build target available in the Makefile and what each produces. For the recommended production build workflow see [Best Practices → Build](../best-practices/build.md).

## Prerequisites

- A C++14-capable compiler, **modern by default**. **Clang is recommended** — across the benchmark sweep (hg38, 5M read pairs, `-t 16`) bwa-mem3 built with clang runs ~5–10% faster on x86 (AVX2, on AWS `c6a`; the AVX-512 `c7a` gain is smaller — see the per-arch record) and ~6% faster on ARM (NEON, on AWS Graviton4 `c8g`) than the same source built with g++, because older compilers emit redundant SIMD ops a modern clang already elides (full per-arch record — workload, host, architecture, and SIMD tier — in [Best Practices → Build](../best-practices/build.md)). To keep an accidentally-slow build from being mistaken for bwa-mem3 being slow, the build **fails by default on a compiler below the supported floor**: **clang ≥ 19** (recommended — what bioconda and the performance benchmarks ship), **GCC ≥ 15** (acceptable, ~5% slower on ARM), or **Apple clang ≥ 15** on macOS. A bare `make` defaults to g++: it builds (with a warning suggesting clang) only when g++ meets the **GCC ≥ 15** floor, and otherwise fails at the floor check as above; pass `CXX=clang++ CC=clang` to build with clang. To build anyway on an older toolchain (packagers on older distros, compatibility testing, deliberate A/B), pass `ALLOW_UNSUPPORTED_COMPILER=1`. The floor versions are overridable — e.g. `GCC_MIN=13` — for a distro that sets its own policy.
- GNU make 3.81+.
- CMake 3.12+ (required only when `USE_MIMALLOC=1`, which is the default).
- autoconf, automake, autoconf-archive, libtool, pkg-config — `ext/htslib`'s build runs `autoreconf -i && ./configure` and locates zlib via `pkg-config`.
- zlib development headers — htslib links against zlib.
- libdeflate development headers — `src/fast_reader.c` uses libdeflate for BGZF block decode (htslib also links it transitively). Debian/Ubuntu: `libdeflate-dev`; RHEL/Fedora: `libdeflate-devel`; macOS: `brew install libdeflate` (the Makefile auto-detects the Homebrew prefix or honours `LIBDEFLATE_PREFIX`). **Amazon Linux 2023 ships no `libdeflate-devel`** — build *and install* it from source (e.g. libdeflate v1.22): `cmake -B build -DCMAKE_INSTALL_PREFIX=/usr/local -DLIBDEFLATE_BUILD_SHARED_LIB=OFF`, then `cmake --build build && sudo cmake --install build`, and set `LIBRARY_PATH=/usr/local/lib64:/usr/local/lib` (CMake installs to `lib` or `lib64` depending on the distro) before `make`.
- OpenMP runtime — libsais and `src/blockbwt.c` use OpenMP to sort suffixes in parallel when indexing. Linux + GCC: libgomp ships with the compiler, nothing extra to install. Linux + Clang: `libomp-dev` (Debian) / `libomp-devel` (RHEL). macOS: `brew install libomp`; the Makefile auto-detects the Homebrew prefix or honours `LIBOMP_PREFIX`.
- `ld.lld` (optional, recommended with clang on Linux) — the default build links `bwa-mem3` with LTO through lld; without it the build still succeeds, without LTO. Debian/Ubuntu: `lld` (or `lld-19` from apt.llvm.org); RHEL/Fedora: `lld`; the LLVM release tarballs include it. See [Link-Time Optimization](#link-time-optimization-lto).
- Git submodules initialised: `git submodule update --init --recursive`.

See [Getting Started → Installation](../getting-started/installation.md) for the full per-platform install commands.

> **Warning — Submodules must be present**
>
> The build will fail with a clear error message if any of the required submodules
> (`ext/libsais`, `ext/htslib`, `ext/mimalloc`, `ext/sse2neon`) are missing.
> Always clone with `--recursive` or run `git submodule update --init --recursive` before `make`.

## Standard builds

### Default build (host-native)

```bash
make                       # g++ ≥ 15: builds + warns; older g++ fails (see Prerequisites)
make CXX=clang++ CC=clang  # recommended: ~5–10% faster on x86, ~6% on ARM
```

On x86 hosts this is equivalent to `make single` (see below): one binary
containing all five SIMD tiers, dispatched in process at startup. On
Apple Silicon and other aarch64 hosts the Makefile detects the
architecture and builds a single ARM64 binary with one NEON kernel TU.

The resulting binary is `bwa-mem3` in the repo root.

### Single multi-tier x86 build (default on x86)

```bash
make single                       # alias of the default `make`
make BASELINE_ARCH=avx512bw       # raise non-kernel TU compile baseline
```

Builds one `bwa-mem3` binary. The four hand-tuned kernel TUs in
`KERNEL_SRCS` (`bandedSWA.cpp`, `kswv.cpp`, `ksw.cpp`,
`sam_encode.cpp`) are compiled five times each — once per supported
tier (`sse41` / `sse42` / `avx` / `avx2` / `avx512bw`) — and dispatched
at runtime via `__builtin_cpu_supports`. Non-kernel TUs compile once at
`BASELINE_ARCH` (default `avx2` since PR #84). See
[Single-binary SIMD dispatch (x86)](launcher.md) for the full design.

#### Function alignment

Every x86 build (multi-tier or single-tier) also compiles bwa-mem3's own
C and C++ sources, and the test objects built with the same flags, with
`-falign-functions=64` (`CODE_ALIGN_FLAGS`, see [Build knobs](#build-knobs)).
Each function the compiler emits for that source then starts on a 64-byte
boundary, so the position of a kernel's loops within a 64-byte block no
longer depends on the size of unrelated code. The few functions the
compiler makes itself (static-initializer, TLS-init and OpenMP reduction
thunks) keep the default alignment, as do libsais, the vendored libraries
and every arm64 build. In the default multi-tier binary (Linux x86-64,
clang 19.1.7, full LTO) the padding costs about 16 KB (+0.6% `.text`).

The hot SIMD kernels' loops are sensitive to their position against 64-byte fetch blocks. At the
compiler's default 16-byte function alignment that position follows link order, so a commit that
only grows an unrelated function can move a kernel and change its speed with byte-identical
instructions. With the flag a function's address still moves when earlier code grows, but only in
64-byte steps. The flag covers every function, not only the kernel sources, because the hot
non-kernel functions (seeding, chaining, SAM formatting) shift the same way. It affects code
placement only: the instructions are unchanged.

- Measured on a Zen 3 host (EPYC 7R13, AVX2 tier, clang 19.1.7, hg38, 5M-pair WGS slice, `-t 16`):
  a change confined to the seeding code moved the AVX2 mate-rescue kernel from a 64-byte-aligned
  start to 32 mod 64, and mate rescue took 7% more time (0.6% more whole-run CPU). With the flag on
  both builds the difference was gone.
- The flag against no flag, same-host A/B on each x86 tier (Zen 4 AVX-512BW and forced AVX2,
  Sapphire Rapids AVX-512BW, Zen 3 AVX2; clang 19.1.7, hg38 5M-read WGS runs): whole-run CPU moved
  by less than 0.4% on Zen 4 and Sapphire Rapids, about the size of the identical-binary A/A. On
  Zen 3 three runs disagreed (-0.6% to +0.7% paired-end; one `--meth` run +1.5%).

### Single-tier x86 builds

Pass `arch=<target>` to compile the non-kernel code for one tier (useful
on clusters with uniform hardware); the kernels still dispatch at runtime:

| Command | SIMD level | `ARCH_FLAGS` |
|---|---|---|
| `make arch=avx2` | AVX2 | `-mavx2 -mbmi -mbmi2 -mlzcnt -mmovbe -mpopcnt` |
| `make arch=avx512bw` | AVX-512BW | `-mavx512f -mavx512bw -mprefer-vector-width=256 -mbmi -mbmi2 -mlzcnt -mmovbe -mpopcnt` |
| `make arch=native` | host CPU features | `-march=native` |

`ARCH_FLAGS` applies to the non-kernel code only. The kernel objects are compiled at every
tier with their own `KERNEL_FLAGS_<tier>`, whatever `arch=` is, and dispatched at runtime. The
`avx512bw` kernels also use AVX-512VL and DQ, so they run only on a CPU that reports
AVX-512BW, VL and DQ; elsewhere the dispatcher runs the `avx2` kernels, including in an
`arch=avx512bw` binary on a CPU that has AVX-512BW without VL or DQ.

`arch=sse41`, `arch=sse42`, and `arch=avx` are refused at configure time: the batched mate-rescue kernels require AVX2+ and the pre-AVX2 scalar fallback was removed, so AVX2 is the minimum x86 tier.

For Intel compiler (`icpc` / `icpx`) the flags differ slightly; see the
Makefile for the `ifeq ($(CXX), icpc)` branches. The `avx512bw` target
keeps the `-mprefer-vector-width=256` cap from PR #86 — see
[`BASELINE_ARCH=avx512bw` build flag](../whats-different/avx512-baseline.md)
for the empirical perf characterization.

### ARM64 / Apple Silicon build

```bash
make arch=arm64
```

Compiles a single binary `bwa-mem3` with one NEON kernel TU. See
[Apple Silicon / NEON port](neon-port.md) for background.

## Tuned builds

### Profile-Guided Optimization (PGO)

The default build already uses PGO: with LLVM clang on Linux it compiles every C++ TU of the binary with the committed profile for its architecture (`pgo/x86_64.profdata`, `pgo/aarch64.profdata`), except the sources listed under [Sources built without the profile](../performance/pgo.md#sources-built-without-the-profile). `PGO=auto` (the default) falls back to a build without it when the toolchain cannot use the profile, `PGO=on` fails instead, and `PGO=off` opts out. `bwa-mem3 version` prints the profile it was built with (`PGO: x86_64-<sha>`), `PGO: custom` for a profile of your own, or `PGO: off`; `make -s print-BWA_PGO_MODE` shows the mode without building. The compile rules add the profile after `CXXFLAGS`, so a command-line `CXXFLAGS` does not drop it, and the `PGO:` line follows the resolved mode. The test objects are compiled without it.

`make pgo-check` lists the functions whose committed profile is stale for the current source and fails if there are any (the release workflow runs it). Refreshing the committed profiles (`make pgo-generate`, then `scripts/pgo-train.sh pgo/train.manifest`) and training a profile of your own (`make pgo-generate`, a training run, `make pgo-use`) are described in [Performance → PGO build](../performance/pgo.md).

```bash
make pgo-clean      # remove pgo_profiles/ and the PGO binaries
```

### Link-Time Optimization (LTO)

The default build links the `bwa-mem3` binary with clang link-time optimization where the toolchain supports it, so a plain `make CXX=clang++ CC=clang` on Linux with `ld.lld` installed already produces an LTO binary. `LTO=` selects the mode:

| `LTO=` | Effect |
|---|---|
| `auto` _(default)_ | Full LTO when `CXX` and `CC` are clang on Linux and a probe compiles C/C++ fat objects, archives them with `AR`, and links both ordinary and LTO consumers against the system libraries the build uses. The LTO consumer uses `-flto=full -ffat-lto-objects -fuse-ld=lld`; if its first link fails, it retries with `ld.bfd`'s library search directories as `-Wl,-L<dir>` after the build's other search paths. A successful retry retains those flags. Otherwise a non-LTO build, with a `NOTE` on stderr when clang is found but the compiler, archive, or consumer links are incompatible, or `CC` is not clang. |
| `full` | Full (monolithic) LTO. Fails at parse time when it cannot be had: the archive/consumer probe fails (including any LTO-link search-directory retry), `CXX` or `CC` is not clang, or the host is macOS. |
| `thin` | ThinLTO; same requirements. Measured 0.3-0.9% slower wall time than `full`, with a faster, parallel link. |
| `off` | No LTO. |

`LTO` resolves only for goals that build (clean-only goals leave it off), and `make -s print-BWA_LTO_MODE` prints the mode a build would use.

What it needs: clang with `-ffat-lto-objects` (clang 18 and later; the build's floor is clang 19) for both `CXX` and `CC`, and `ld.lld` (Debian/Ubuntu `lld` or `lld-19`; it is included in the LLVM release tarballs). GCC builds, macOS builds (Apple clang has no `-ffat-lto-objects` for Mach-O) and `ASAN=1` / `MSAN=1` / `COVERAGE=1` builds link without LTO. Unlike `ld.bfd`, lld has no built-in library search path, so a library that only `ld.bfd` finds (for example libdeflate installed under `/usr/local/lib64` by the Amazon Linux route above, without `LIBRARY_PATH` set) fails the first test link; the retry then adds `ld.bfd`'s search directories (the `SEARCH_DIR` entries of `ld.bfd --verbose` that exist and contain no whitespace or shell-special characters; accepted characters are ASCII letters, digits, and `_./+=:-`) to the lld link as `-Wl,-L<dir>`, so the build still gets LTO. The clang driver places those after its own toolchain directories and after the build's own `-L` paths, so they never shadow the vendored libraries, and a leading `=` is kept so a sysroot toolchain resolves them inside its sysroot. `make -s print-BWA_LTO_LIBDIRS` prints the flags it added (empty when the first test link succeeded). A library in a directory neither linker searches still needs `LIBRARY_PATH` or `LDFLAGS=-L...`. A packaged build (for example a conda recipe) gets LTO only if its build environment provides `ld.lld`; otherwise it builds exactly as before.

Only the objects that go into the binary are compiled for LTO, and only the link that produces `bwa-mem3` is an LTO link. The objects are *fat* LTO objects: each `.o` carries native code as well as the bitcode the LTO link reads. `libbwa.a` therefore stays an ordinary static archive for anything else that links it (the standalone tests, the doctest suites in `test/`, out-of-tree harnesses): those links use the native code, and no test binary pays for an LTO link. The probe verifies that the selected `AR` (default: `ar`) produces an archive both kinds of consumer can link. An incompatible binutils LTO plugin can prevent this even when clang and lld work together. Set `AR` to a compatible archiver to retain LTO; `LTO=auto` instead falls back to non-LTO if the probe fails. Third-party libraries (`htslib`, `mimalloc`, `zlib-ng`) are linked without LTO; libsais is LTO'd with the rest.

Measured on hg38 with clang 19.1.7 (HG00096 5M-pair WGS slice at `-t 16`, its first 200k pairs at `-t 1`), 6 rotated rounds per build, medians of the per-round change against `LTO=off`. Every LTO build was faster than `LTO=off` in all 6 rounds, and the SAM output (without `@PG`) was byte-identical across `off`, `thin` and `full` in every run, including `--compat=bwa-mem2` and, on x86, with `BWAMEM3_FORCE_TIER=avx2` and `avx512bw`.

| Host | Run | `LTO=off` wall | `thin` wall / CPU | `full` wall / CPU |
|---|---|---|---|---|
| AWS Graviton4 `c8g.4xlarge` (NEON) | 5M, `-t 16` | 42.6 s | -1.2% / -1.2% | **-1.7% / -1.7%** |
| AWS Graviton4 `c8g.4xlarge` (NEON) | 200k, `-t 1` | 29.5 s | -1.0% / -1.1% | **-1.7% / -1.7%** |
| AMD Zen 4 `c7a.4xlarge` (AVX-512BW) | 5M, `-t 16` | 42.3 s | -2.8% / -3.1% | **-3.1% / -3.1%** |
| AMD Zen 4 `c7a.4xlarge` (AVX-512BW) | 200k, `-t 1` | 27.4 s | -2.6% / -2.9% | **-3.5% / -3.8%** |

The binary shrinks from 8.7 MB to 7.9 MB on arm64 and from 9.1 MB to 8.1 MB on x86 with full LTO.

The gain comes from cross-file inlining of the glue around the SIMD kernels (seeding, chaining, the extension driver, paired-end post-processing); the kernels themselves are single translation units and do not change. On x86 the per-tier kernel objects keep their own ISA: the inliner does not move a function into a caller compiled for a narrower ISA, and a scan of the linked binaries for AVX-512 instructions finds them in the same functions with and without LTO. The cost is build time: the full-LTO link of `bwa-mem3` is single-threaded and adds about 15-20 s to a clean `-j16` build (ThinLTO: 2.5-6 s). For a faster edit-compile loop, build with `LTO=thin` or `LTO=off`.

The older `lto-build` target is still available for GCC LTO and single-ISA cross-builds; it turns the default LTO and the committed PGO profile off for its own build, so it measures its LTO alone:

```bash
make lto-build                                 # builds bwa-mem3.lto (native arch)
make lto-build LTO_ARCH=avx2                   # explicit arch
make lto-clean
```

`lto-build` compiles with `-j1`, whatever `-j` it is given, and only its link is parallel (with GCC,
`-flto=<cores>`). This works around a failure of GCC LTO under Docker BuildKit
([#121](https://github.com/fg-labs/bwa-mem3/issues/121)), seen on every linux/amd64 build but not on
linux/arm64:

```text
make[2]: *** write jobserver: Bad file descriptor.  Stop.
lto-wrapper: fatal error: make returned 2 exit status
```

GNU make 4.3 passes its jobserver to sub-makes as a pair of pipe file descriptors named in
`MAKEFLAGS`. In the chain `make` → `gcc -flto` → `lto-wrapper` → `make`, GCC marks descriptors it does
not recognise close-on-exec, so the last `make` finds the numbers in `MAKEFLAGS` but the descriptors
closed. With `-j1` no jobserver is advertised, and `lto-wrapper`'s `make` opens its own for the
parallelism `-flto=<cores>` asks for. These do not help:

- `-flto=auto`: GCC 12 still tries to use the jobserver.
- `-flto=<cores>` alone: `lto-wrapper`'s `make` still inherits `MAKEFLAGS`.
- Clearing `MAKEFLAGS` and giving the inner make its own `-j<cores>`: its new descriptors are closed the
  same way.

`--jobserver-style=fifo` (GNU make 4.4 and later) would avoid the problem, but Debian Bookworm ships make
4.3. The serial compile makes the build slower; the link stays parallel. The result is the same as
without `-j1`. Clang's `-flto=thin` does not use the make jobserver and is not affected.

### Compute-only profile binary

Used when profiling CPU hotspots without I/O noise. The `-DDISABLE_OUTPUT` flag short-circuits all BAM/SAM write paths and the file-open / header-emit step, so only alignment work contributes to wall time.

```bash
make profile-build                             # builds bwa-mem3.profile (native)
make profile-build PROFILE_ARCH=avx2          # explicit arch
./bwa-mem3.profile mem -t 16 ref.fa R1.fq.gz R2.fq.gz

make profile-clean
```

## Build knobs

| Variable | Default | Effect |
|---|---|---|
| `USE_MIMALLOC` | `1` | Include mimalloc; set `0` to use the system allocator |
| `ASAN` | _(unset)_ | Set to any non-empty value to enable AddressSanitizer (forces `USE_MIMALLOC=0`); `test-binaries` builds the doctest binaries with it too |
| `COVERAGE` | _(unset)_ | Set to enable `--coverage` at `COVERAGE_OPT` for gcov line-level coverage |
| `COVERAGE_OPT` | `-O0` | Optimization level of a `COVERAGE=1` build. `-O0` maps gcov lines 1:1 to source; CI's coverage job uses `-O1`, which runs the tests faster but reports some inlined lines and small functions under their caller |
| `LTO` | `auto` | Link-time optimization: `auto`, `thin`, `full` or `off` (see [Link-Time Optimization](#link-time-optimization-lto)) |
| `CODE_ALIGN_FLAGS` | `-falign-functions=64` on x86, empty on arm64 | Function alignment for bwa-mem3's own C and C++ sources (see [Function alignment](#function-alignment)). `make CODE_ALIGN_FLAGS=` builds with the compiler's default alignment; set it on the `make` command line, since a value in the environment is ignored. A command-line `CXXFLAGS` replaces it for the non-kernel C++ sources, as it does their `-O3` |
| `PGO` | `auto` | Profile-guided optimization from the committed `pgo/<arch>.profdata`: `auto`, `on` or `off` (see [Profile-Guided Optimization](#profile-guided-optimization-pgo)) |
| `PGO_EXCLUDE` | `src/fm_index_writer.cpp` | C++ sources compiled without the committed profile, each spelled `src/<name>.cpp` (any other entry fails): each one's unsuffixed object and, for a kernel source on x86, its per-tier copies. Empty profiles every other source (on x86, `src/ksw.o` and `src/sam_encode.o` stay unprofiled) |
| `PGO_WARN` | _(unset)_ | `1` shows clang's per-function warnings for a stale committed profile, silenced by default, including the ones clang hides by default (templates and inline functions on ELF, and functions with no profile at all) |
| `PGO_DIR` | `pgo` | Directory holding the committed `<arch>.profdata` the default build reads. Not `PGO_PROFILE_DIR` |
| `PGO_PROFILE_DIR` | `pgo_profiles` | Raw-profile directory of `pgo-generate` / `pgo-use` (a profile of your own), with no space in it or in its absolute path; `pgo-clean` removes it, and refuses an empty value, `/`, `PGO_DIR`, the checkout or a directory holding it, or a link to one of these. Not `PGO_DIR` |
| `PGO_ARCH` | _(unset)_ on x86, `arm64` on ARM | `pgo-generate` / `pgo-use`: unset builds the default (multi-tier on x86) binary; a value of `arch=` builds with that baseline (on x86 the binary still links every kernel tier and dispatches at run time; see [PGO build](../performance/pgo.md#training-your-own-profile)) |
| `PGO_STALE_MAX` | `0` | Most functions with a stale profile `make pgo-check` accepts before it fails |
| `PGO_TIERS` | `avx512bw avx2` | Read by `scripts/pgo-train.sh`, not by make: the x86 tiers it trains the committed profile at |
| `LLVM_PROFDATA` | _(unset)_ | `llvm-profdata` that `pgo-use` and `scripts/pgo-train.sh` merge raw profiles with; unset, the first of the one `$(CXX)` names, `llvm-profdata-<clang major>` and an unversioned `llvm-profdata` that reports the clang's LLVM major (one of another major is skipped) |
| `EXTRA_CXXFLAGS` | _(empty)_ | Appended to `CXXFLAGS`; forwarded through the PGO targets (`pgo-generate`, `pgo-use`), `profile-build` and `lto-build`, ahead of the flags each of those adds |
| `EXTRA_CFLAGS` | _(empty)_ | Appended last to the C flags of the FASTQ reader and of the batched suffix sort (`-g -O3` plus the arch flags), e.g. `EXTRA_CFLAGS=-O0` to debug them; forwarded through the PGO targets and `lto-build` |
| `CPPFLAGS` | _(environment)_ | Preprocessor flags from the environment, e.g. a packager's `-D_FORTIFY_SOURCE=2`; the Makefile appends its own defines to them. Any `-O` level in an environment `CPPFLAGS` (conda-forge's compiler activation exports `-O2` there) is stripped, so the Makefile's per-target levels win: `-O3` for the aligner, `-O1` under `ASAN`/`MSAN`, and `COVERAGE_OPT` under `COVERAGE=1`. Set the optimization level with `EXTRA_CXXFLAGS` / `EXTRA_CFLAGS` instead. A `-DNDEBUG` in `CPPFLAGS` (conda's has one) is stripped too (the single-token spellings `-DNDEBUG` and `-DNDEBUG=<v>` only), so plain `assert()` calls stay live in packaged builds as in every other build of this repository without an explicit opt-out; to build bwa-mem3's own sources without them on purpose, pass `EXTRA_CXXFLAGS=-DNDEBUG` (plus `EXTRA_CFLAGS=-DNDEBUG` for the C sources), which is not filtered (`xassert()` stays live either way). The opt-out does not reach the bundled htslib, which is configured with the filtered `CPPFLAGS` and so keeps its own asserts; a package that links a system htslib (Bioconda uses conda-forge's) is unaffected. Pass it in the environment, not as `make CPPFLAGS=...`: a command-line value replaces every define the Makefile adds itself (`-DENABLE_PREFETCH`, `-DUSE_MIMALLOC=1`, the sse2neon `-D__SSE*__` shims, `-DCACHE_LINE_BYTES`, ...), and reaches `test/Makefile` unfiltered |
| `CXX` | `c++` | Compiler. Paired `CC` is auto-derived from `CXX` for libsais and bwa-mem3's own C sources. |

Settings that the top-level `Makefile` and `test/Makefile` share (platform detection, the
Homebrew prefix lookup, the ARM defaults, the sse2neon defines) are in `common.mk`, which both
include.

## Incremental builds and header dependencies

Every compile emits a sidecar `.d` file next to its object listing the headers that
translation unit included (`-MMD -MP`), and the Makefile includes them, so editing a header
rebuilds exactly the objects that read it. There is no `make depend` step to remember.

Objects additionally depend on `.build-flags`, a stamp holding the expanded compile flags
and the first line of each compiler's `--version`. It is rewritten only when that text
changes, so switching flags (`make arch=avx2` after `arch=sse41`, adding `ASAN=1`, changing
`CXX`) or upgrading a compiler in place rebuilds the objects built with the old ones, while
editing an unrelated part of the Makefile does not. `CPPFLAGS`, `CXXFLAGS`, `CFLAGS`,
`LDFLAGS` and `INCLUDES` from the environment get the Makefile's own flags appended once,
not again in each recursive make, so the default goal and a direct goal such as
`make kt_for_pool_test` record the same text (on x86, name the baseline tier:
`make arch=avx2 kt_for_pool_test`) and neither recompiles the other's objects. `libbwa.a` likewise depends on
`.build-objs`, a stamp holding the list of its members, so adding or removing a source
rebuilds the archive but no other object. The binary depends on `.build-link`, a stamp
holding the link flags and the kernel-tier objects, so changing only `LDFLAGS` or
`LIBS_EXTRA`, or going from `make arch=avx2` to the default multi-tier build, relinks it.
The stamps hold flag text, not the contents of files the flags name: after replacing a
profile passed as `EXTRA_CXXFLAGS=-fprofile-use=...`, run `rm -f .build-flags` so the next
`make` rebuilds. `make clean` would also do it, but deletes `pgo_profiles/`.

`libbwa.a.flags` records the flags `libbwa.a` was built with. `make -C test` compiles the test
objects with the same arch flags, and rebuilds them when the recorded flags change. A library
built with `EXTRA_CXXFLAGS` or, on ARM, `ARM_CPU`, `ARM_TUNE` or `ARM_CACHE_LINE` needs the same
settings on the `make -C test` command line. One built with `CXXFLAGS` in the environment needs
the same `CXXFLAGS` in the environment of `make -C test`: an `-march` there can change the SIMD
width, and on the command line it would drop the recorded arch flags. Changing only these settings
does not rebuild existing test objects, so run `make -C test clean` first.

All are build artifacts: `make clean` removes them and `.gitignore` covers them.
`test/regression/make_header_deps.sh` guards the mechanism — it enumerates the Makefile's
object lists and checks that every one of them that the tree has actually *built* has a
generated `.d`, so a compile rule added without `$(DEPFLAGS)` fails the check. Objects absent
from the build tree are skipped (a run that skipped everything fails), so run it against a
tree built the way you want covered. CI runs it on the canonical row.

A submodule bump is handled the same way. `libhts.a`, `libz-ng.a` and the mimalloc library each
depend on a stamp holding their submodule commit, plus the CMake flags for the two CMake builds
and, for htslib, the commit of its nested htscodecs submodule and the configure options
(`ext/.htslib-source`, `ext/zlib-ng/build/.bwa-mem3-source`, `ext/mimalloc/build/.bwa-mem3-source`).
The stamp is rewritten only when that text changes, so `git submodule update` followed by `make`
rebuilds the archive whose submodule moved (htslib through `autoreconf` and `configure`) instead
of linking the old one. Without git metadata, or when git fails in the submodule (with a
warning), the stamp records the version line of the library's header instead, which misses bumps
between releases. `make -n` never rewrites a stamp, so a dry run neither rebuilds nor reports a
pending rebuild. htslib is built only for goals that link against it, alongside the compiles:
`make libbwa.a` and `make print-<VAR>` do not build it, so ask for `ext/htslib/libhts.a` as well
when linking `libbwa.a` into something else. The same script checks those stamps.

Packagers can name an installed library's file in `HTS_LIB` or `MIMALLOC_LIB` on the make command
line. Building `bwa-mem3` then does not build that bundled library, and make never rebuilds or
removes the installed one (`test/regression/make_external_libs.sh`). These variables do not tell
the linker where to look: also set `LDFLAGS=-L<dir>` in the environment for htslib (the link uses
`-lhts`), `MIMALLOC_LDFLAGS` for mimalloc on macOS, and an rpath if the loader needs one. Start from
a clean tree. The test binaries and `lto-build` still build bundled libraries.

The Makefile also states its default goal (`.DEFAULT_GOAL`) rather than letting make fall back
to the first target of the first rule. `myall` has a rule only for a bare `make`; once `arch=`
is set — which CI's build step and `single:`'s own recursion both do — the goal is `all`, and
without the explicit setting any rule added above `all:` would take that slot instead. An
object landing there makes a build compile one file, exit 0, and produce no binary.
`test/regression/make_default_goal.sh` guards it, also on the canonical row.

## Cleaning

```bash
make clean
```

Removes object files, dependency files, `libbwa.a`, all binaries, test binaries, libsais objects, htslib, and the mimalloc build tree.

```bash
make docs-clean
```

Removes only the mdbook build output (`docs/book/`). See the [Documentation targets](#documentation-targets) below for the full list.

## Documentation targets

| Target | Action |
|---|---|
| `make docs` | Build the mdbook into `docs/book/html/` |
| `make docs-serve` | Live-preview at `http://localhost:3000` |
| `make docs-cli` | Capture `--help` output for each subcommand into `docs/_generated/cli/` |
| `make docs-clean` | Remove `docs/book/` |
| `make docs-install-tools` | `cargo install` mdbook, mdbook-mermaid, and mdbook-linkcheck2 |

The build runs the [mdbook-linkcheck2](https://github.com/marxin/mdbook-linkcheck2) backend, which **fails the build on a dead internal link** (a link to a page that does not exist). This guards against broken cross-references reaching the published site — mdBook on its own only warns. External (web) links are not checked, and bracketed literal text in the captured CLI snippets (e.g. `[P]`) is reported only as a non-fatal warning. Because a second output backend is configured, the HTML site is written to `docs/book/html/` rather than `docs/book/`.

---

**See also:**
[SIMD dispatch architecture](simd-dispatch.md) ·
[Single-binary SIMD dispatch (x86)](launcher.md) ·
[Best Practices → Build](../best-practices/build.md) ·
[Performance → PGO build](../performance/pgo.md) ·
[Apple Silicon / NEON port](neon-port.md)
