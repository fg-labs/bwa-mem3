##/*************************************************************************************
##                           The MIT License
##
##   BWA-MEM2  (Sequence alignment using Burrows-Wheeler Transform),
##   Copyright (C) 2019  Intel Corporation, Heng Li.
##
##   Permission is hereby granted, free of charge, to any person obtaining
##   a copy of this software and associated documentation files (the
##   "Software"), to deal in the Software without restriction, including
##   without limitation the rights to use, copy, modify, merge, publish,
##   distribute, sublicense, and/or sell copies of the Software, and to
##   permit persons to whom the Software is furnished to do so, subject to
##   the following conditions:
##
##   The above copyright notice and this permission notice shall be
##   included in all copies or substantial portions of the Software.
##
##   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
##   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
##   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
##   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
##   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
##   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
##   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
##   SOFTWARE.
##
##Contacts: Vasimuddin Md <vasimuddin.md@intel.com>; Sanchit Misra <sanchit.misra@intel.com>;
##                                Heng Li <hli@jimmy.harvard.edu> 
##*****************************************************************************************/

ifneq ($(portable),)
	STATIC_GCC=-static-libgcc -static-libstdc++
endif

EXE=		bwa-mem3
#CXX=		icpc
# Pair CC with CXX for the toolchains we know about so the C TUs (libsais.c,
# src/blockbwt.c and the FASTQ reader, src/fast_reader*.c and src/fr_fastq.c) don't silently
# fall back to make's default `cc`, which can drift from CXX (e.g. CXX=icpx +
# CC=gcc would mix toolchains). The compiler floor below checks $(CXX) only.
ifeq ($(CXX), icpc)
	CC= icc
else ifeq ($(CXX), icpx)
	CC= icx
else ifeq ($(CXX), g++)
	CC= gcc
    # bwa-mem3 is consistently faster when built with clang than with g++
    # (~5-10% lower wall + CPU on x86; see
    # docs/src/best-practices/build.md). g++ is GNU make's default CXX, so a
    # bare `make` lands here — but the nudge is deliberately UNguarded by
    # $(origin CXX), so an explicit `CXX=g++` sees it too: the recommendation
    # holds either way. (The else-branch below guards its hint on
    # $(origin CC) because that one flags a real hazard — a defaulted CC
    # mixing toolchains — which an explicit CC cannot hit.) NOTE: space-indented, not
    # tab — a tab-prefixed $(warning) is parsed as a recipe by GNU make 3.81
    # ("commands commence before first target"). Matches the space-indented
    # warning in the else-branch below.
    $(warning bwa-mem3: building with g++. clang builds run ~5-10% faster on x86 — consider `make CXX=clang++ CC=clang`. See docs/src/best-practices/build.md.)
else ifeq ($(CXX), clang++)
	CC= clang
else ifeq ($(CXX), c++)
	# `c++` is GNU make's default and on every system we ship to it is
	# symlinked to the same toolchain as `cc`, so the pairing is safe.
	CC= cc
else
    # Wrappers (`ccache g++`), versioned binaries (`g++-13`), and
    # cross-compilers don't match any case above. Only warn if CC truly
    # is the make-default — operators who pin both CXX and CC explicitly
    # already know what they're doing and shouldn't see a spurious hint.
    ifeq ($(origin CC),default)
        $(warning Unrecognized CXX='$(CXX)'; CC will fall back to default '$(CC)' which may not match CXX. Set CC explicitly to avoid mixing toolchains for libsais.c.)
    endif
endif

# ---- Compiler version floor -------------------------------------------------
# bwa-mem3's shipping and benchmarked builds use clang-19 (bioconda forces
# clang; the performance benchmark suite builds with clang-19). Older toolchains
# produce materially slower binaries: clang-19 is ~5% faster than gcc-15 and
# ~15%+ faster than gcc-11 on ARM (~5-16% on x86), because older compilers emit
# redundant SIMD ops (e.g. extra blend mask-broadcasts) that a modern clang
# already elides. To keep an accidentally-slow build from being mistaken for
# bwa-mem3 being slow, a bare `make` on a below-floor compiler FAILS. Deliberate
# builds on old toolchains (packagers on older distros, compatibility CI, A/B
# tests) opt out with ALLOW_UNSUPPORTED_COMPILER=1.
#
# Thresholds are overridable (?=) so a distro/packager can set its own policy.
# Apple clang has its own, lower floor because its version numbers do not track
# upstream LLVM.
CLANG_MIN      ?= 19
GCC_MIN        ?= 15
APPLECLANG_MIN ?= 15

# The floor gates *builds* — clean-only goals invoke no compiler (they just
# `rm` artifacts) and so must not require a floor-passing toolchain. Without
# this, `make clean` on GNU make's default CXX (`g++`, i.e. gcc-13 on Ubuntu
# 24.04) trips the parse-time $(error) below and aborts — breaking both
# contributor cleanups and any CI step that runs `make clean` before a build
# with a pinned CXX (e.g. the kswv ASan steps in proto-neon-kswv.yml, which
# `make clean` bare, then `make ... CXX="ccache clang++-19"`). Enforce only when
# a real build is requested: a bare `make` (empty MAKECMDGOALS → the default
# build goal) or any goal list containing a non-clean target still enforces it;
# a goal list of clean targets only is exempt.
FLOOR_EXEMPT_GOALS := clean pgo-clean profile-clean lto-clean
ifeq ($(strip $(MAKECMDGOALS)),)
    ENFORCE_COMPILER_FLOOR := 1
else ifeq ($(strip $(filter-out $(FLOOR_EXEMPT_GOALS),$(MAKECMDGOALS))),)
    ENFORCE_COMPILER_FLOOR :=
else
    ENFORCE_COMPILER_FLOOR := 1
endif

ifeq ($(ENFORCE_COMPILER_FLOOR),1)
ifneq ($(ALLOW_UNSUPPORTED_COMPILER),1)
    # Family from the --version banner; major from -dumpversion (gcc/clang/Apple
    # clang all report a usable "<major>[.minor.patch]" there). If $(CXX) can't
    # be probed (missing, or an unrecognized toolchain), CXX_KIND stays empty and
    # the floor is not enforced — fail open, never block an unknown-but-working CXX.
    CXX_VER_1ST  := $(shell $(CXX) --version 2>/dev/null | head -1)
    CXX_VER_FULL := $(shell $(CXX) --version 2>/dev/null)
    CXX_MAJOR    := $(shell $(CXX) -dumpversion 2>/dev/null | cut -d. -f1)
    ifneq (,$(findstring Apple clang,$(CXX_VER_1ST)))
        CXX_KIND  := Apple clang
        CXX_FLOOR := $(APPLECLANG_MIN)
    else ifneq (,$(findstring clang,$(CXX_VER_1ST)))
        CXX_KIND  := clang
        CXX_FLOOR := $(CLANG_MIN)
    else ifneq (,$(findstring Free Software Foundation,$(CXX_VER_FULL)))
        CXX_KIND  := gcc
        CXX_FLOOR := $(GCC_MIN)
    else
        CXX_KIND  :=
    endif
    ifneq ($(CXX_KIND),)
    ifneq (,$(CXX_MAJOR))
    ifeq ($(shell test $(CXX_MAJOR) -lt $(CXX_FLOOR) 2>/dev/null && echo old),old)
        $(info )
        $(info bwa-mem3: unsupported compiler -- $(CXX_KIND) $(CXX_MAJOR) is below the floor ($(CXX_KIND) >= $(CXX_FLOOR)).)
        $(info )
        $(info   Modern compilers are REQUIRED for performance. clang-19 -- what bioconda and the)
        $(info   performance benchmarks ship -- is ~5% faster than gcc-15 and ~15%+ faster than gcc-11)
        $(info   on ARM (~5-16% on x86); older compilers emit redundant SIMD ops a modern clang elides.)
        $(info   An old-compiler build is needlessly slow and must not be benchmarked as representative.)
        $(info )
        $(info   Fix (recommended): install clang >= $(CLANG_MIN) and build with `make CXX=clang++ CC=clang`.)
        $(info   Or gcc >= $(GCC_MIN) (acceptable, ~5% slower on ARM).)
        $(info   Override (packagers / compat CI / deliberate A/B on old toolchains):)
        $(info       make ALLOW_UNSUPPORTED_COMPILER=1 ...)
        $(info )
        $(error unsupported compiler: $(CXX_KIND) $(CXX_MAJOR) < $(CXX_FLOOR); set ALLOW_UNSUPPORTED_COMPILER=1 to override)
    endif
    endif
    endif
endif
endif
# -----------------------------------------------------------------------------

# AddressSanitizer support for catching kswv rowMax / SIMD store overruns
# in regression tests (e.g. kswv_nrow_zero_test). Opt-in with `make ASAN=1 ...`
# Forces USE_MIMALLOC off: mimalloc's malloc override interposes before asan
# and the two can't coexist cleanly. Uses `override` so an explicit
# `USE_MIMALLOC=1` on the command line cannot re-enable the incompatible
# allocator under the sanitizer. CXXFLAGS picks up $(ASAN_FLAGS)
# unconditionally later in the file; it stays empty when ASAN is unset.
ifneq ($(strip $(ASAN)),)
    override USE_MIMALLOC = 0
    ASAN_FLAGS   = -fsanitize=address -fno-omit-frame-pointer -O1
    LDFLAGS     += -fsanitize=address
    CFLAGS      += $(ASAN_FLAGS)
endif

# MemorySanitizer support for catching uninitialized reads, specifically the
# padded-lane input fields the SW kernels read back (see
# kernel_padded_lane_uninit_test). Opt-in with `make MSAN=1 ...`. MSan is a
# clang-only instrumentation; it forces USE_MIMALLOC off via `override` (mimalloc's
# malloc override interposes before the sanitizer runtime, and `override` keeps a
# command-line USE_MIMALLOC=1 from re-enabling it) and reuses the ASAN_FLAGS
# slot so the flags reach CXXFLAGS/CFLAGS/the test link lines unconditionally.
# ASAN and MSAN are mutually exclusive; ASAN wins if both are set.
ifneq ($(strip $(MSAN)),)
ifeq ($(strip $(ASAN)),)
    override USE_MIMALLOC = 0
    ASAN_FLAGS   = -fsanitize=memory -fsanitize-memory-track-origins=2 -fno-omit-frame-pointer -O1
    LDFLAGS     += -fsanitize=memory
    CFLAGS      += $(ASAN_FLAGS)
endif
endif

# TESTING_BUILD=1 defines BWAMEM3_TESTING which enables test-only injection
# hooks read by simd_dispatch.cpp: BWAMEM3_TESTING_HOST_TIER (simulate an older
# host) and BWAMEM3_TESTING_NO_SCALAR_EXT (simulate an AVX2 host that hides
# BMI1/BMI2/LZCNT/MOVBE/POPCNT). Used by test/regression/host_floor_enforce.sh.
# Production builds leave this unset; integration tests build with
# `make TESTING_BUILD=1`.
ifneq ($(TESTING_BUILD),)
    CXXFLAGS += -DBWAMEM3_TESTING
endif

# mimalloc integration. Default on — see FG-MAIN.md.
# Override with USE_MIMALLOC=0 to build a stock bwa-mem3 without mimalloc.
USE_MIMALLOC ?= 1

# Detect architecture
UNAME_M := $(shell uname -m)
UNAME_S := $(shell uname -s)
# Treat macOS ("arm64") and Linux ("aarch64") as the same ARM build target.
IS_ARM := $(filter $(UNAME_M),arm64 aarch64)

# Where mimalloc lives and where its CMake build writes artifacts.
MIMALLOC_SRC   = ext/mimalloc
MIMALLOC_BUILD = $(MIMALLOC_SRC)/build

# Per-platform library basename. Linux: static archive. macOS: dynamic lib
# (mimalloc's malloc override on macOS requires a dylib + dyld interposing).
ifeq ($(UNAME_S),Darwin)
    MIMALLOC_LIB = $(MIMALLOC_BUILD)/libmimalloc.dylib
    MIMALLOC_CMAKE_FLAGS = -DMI_BUILD_SHARED=ON -DMI_BUILD_STATIC=OFF \
                           -DMI_BUILD_OBJECT=OFF -DMI_BUILD_TESTS=OFF \
                           -DMI_OVERRIDE=ON -DCMAKE_BUILD_TYPE=Release
else
    MIMALLOC_LIB = $(MIMALLOC_BUILD)/libmimalloc.a
    MIMALLOC_CMAKE_FLAGS = -DMI_BUILD_SHARED=OFF -DMI_BUILD_STATIC=ON \
                           -DMI_BUILD_OBJECT=OFF -DMI_BUILD_TESTS=OFF \
                           -DMI_OVERRIDE=ON -DCMAKE_BUILD_TYPE=Release
endif

# Link flags that inject mimalloc's malloc overrides.
# On Linux, --whole-archive forces the linker to keep symbols it would
# otherwise drop (malloc/free would come from libc first). On macOS, we
# just link the dylib; dyld interposes at load time — no --whole-archive
# equivalent is needed (and -force_load does NOT enable malloc interpose).
#
# On macOS we set two rpaths: @executable_path/. is the portable one used
# when the binary ships alongside libmimalloc.dylib; the $(abspath ...)
# rpath is a dev-only fallback that lets the binary run in-tree without
# first copying the dylib. For distribution, the @executable_path rpath
# resolves first and the abspath is harmlessly ignored (or can be removed
# with `install_name_tool -delete_rpath`).
# The abspath rpath is passed as its own -Xlinker argument, single-quoted
# (embedded ' escaped), so a checkout path with spaces, commas or `$` reaches
# the linker verbatim: -Wl, would split it at commas and double quotes would
# let the shell expand `$`.
ifeq ($(USE_MIMALLOC),1)
    ifeq ($(UNAME_S),Darwin)
        MIMALLOC_LDFLAGS = -L$(MIMALLOC_BUILD) -lmimalloc \
                           -Wl,-rpath,@executable_path/. \
                           -Xlinker -rpath -Xlinker '$(subst ','\'',$(abspath $(MIMALLOC_BUILD)))'
    else
        MIMALLOC_LDFLAGS = -Wl,--whole-archive $(MIMALLOC_LIB) -Wl,--no-whole-archive
    endif
    CPPFLAGS += -DUSE_MIMALLOC=1
else
    MIMALLOC_LDFLAGS =
endif

# ARM/Apple Silicon support
ifneq ($(IS_ARM),)
    ARCH_FLAGS = -DAPPLE_SILICON=1
    # sse2neon flags - define SSE feature macros for translation
    SSE2NEON_FLAGS = -D__SSE__=1 -D__SSE2__=1 -D__SSE3__=1 -D__SSSE3__=1 -D__SSE4_1__=1 -D__SSE4_2__=1
    SSE2NEON_INCLUDES = -Iext/sse2neon
    CPPFLAGS += $(SSE2NEON_FLAGS)
    INCLUDES += $(SSE2NEON_INCLUDES)
    # CPU tuning. Unless ARM_CPU says otherwise the ISA is the compiler's default
    # aarch64 target, so the binary runs on the cores that target covers.
    # Set ARM_CPU=<name> for a core-targeted build, e.g. ARM_CPU=neoverse-v2
    # (Graviton4) or ARM_CPU=native (match the build host); -mcpu sets both the
    # ISA and the scheduling model, so it replaces ARM_TUNE below.
    # ARM_TUNE=<name> picks only the scheduling model (-mtune), which changes
    # instruction order and unrolling but never the instructions a CPU must
    # support. Linux aarch64 defaults to neoverse-v2 (measured on Neoverse V2 and
    # V1; see docs/src/best-practices/build.md). macOS keeps the compiler's
    # default tuning. ARM_TUNE= (empty) restores the compiler default on Linux
    # too. The default is dropped, with a note, if $(CC) or $(CXX) rejects it
    # (older releases, e.g. clang before 16, do not know neoverse-v2, and the
    # compiler floor above checks $(CXX) only). An explicit ARM_TUNE is passed
    # through unchecked.
    # These go in CPPFLAGS (not ARCH_FLAGS) because ARCH_FLAGS is reset with `=`
    # in the arch=arm64 branch below; CPPFLAGS uses `+=` and reaches every C and
    # C++ compile line of this Makefile (not the vendored cmake / configure
    # sub-builds under ext/, which never took ARM_CPU either). test/Makefile
    # builds its own CPPFLAGS and gets the same flags from the ARM_CPU and
    # ARM_TUNE values the test-binaries recipe forwards.
    ifneq ($(UNAME_S),Darwin)
        ARM_TUNE ?= neoverse-v2
        ifeq ($(origin ARM_TUNE),file)
            ARM_TUNE_OK := $(shell $(CC) -mtune=$(ARM_TUNE) -x c -fsyntax-only /dev/null >/dev/null 2>&1 \
                                && $(CXX) -mtune=$(ARM_TUNE) -x c++ -fsyntax-only /dev/null >/dev/null 2>&1 && echo ok)
            ifeq ($(ARM_TUNE_OK),)
                $(info NOTE: $(CC) or $(CXX) does not accept -mtune=$(ARM_TUNE); building with the compiler's default tuning.)
                ARM_TUNE :=
            endif
        endif
    endif
    ifneq ($(ARM_CPU),)
        CPPFLAGS += -mcpu=$(ARM_CPU)
    else ifneq ($(ARM_TUNE),)
        CPPFLAGS += -mtune=$(ARM_TUNE)
    endif
    # Cache-line size used as the minimum SIMD allocation alignment. Apple
    # Silicon uses 128-byte lines; Neoverse/Graviton use 64. Default 128 —
    # over-aligning on a 64-byte core is harmless. A tuned build overrides it
    # with ARM_CACHE_LINE=64.
    ARM_CACHE_LINE ?= 128
    # Reject unsupported alignments before they reach CACHE_LINE_BYTES. An
    # invalid value would make _mm_malloc call posix_memalign with a bad
    # alignment, which returns EINVAL/NULL and is then dereferenced unchecked in
    # the kswv constructor. CACHE_LINE_BYTES must be exactly one supported value:
    # guard the token count first ($(filter) matches per word, so a multi-token
    # value like "64 128" would slip past a bare membership test; this also
    # rejects empty), then the value itself. The supported values are the
    # $(filter) PATTERN and the user value is the text, not the reverse: a user
    # value used as the pattern could carry a `%` wildcard (e.g. ARM_CACHE_LINE=%)
    # that matches everything and passes the check. Fail at parse time with a
    # clear message instead of building a broken binary.
    ifneq ($(words $(ARM_CACHE_LINE)),1)
        $(error ARM_CACHE_LINE must be a single value, 64 or 128 (got '$(ARM_CACHE_LINE)'))
    endif
    ifeq ($(filter 64 128,$(ARM_CACHE_LINE)),)
        $(error ARM_CACHE_LINE must be 64 or 128 (got '$(ARM_CACHE_LINE)'))
    endif
    CPPFLAGS += -DCACHE_LINE_BYTES=$(ARM_CACHE_LINE)
    # Link Accelerate framework on macOS for potential BLAS/vecLib usage
    ifeq ($(UNAME_S),Darwin)
        LIBS_EXTRA = -framework Accelerate
    endif
else
    ARCH_FLAGS = -msse -msse2 -msse3 -mssse3 -msse4.1
endif

CPPFLAGS+=	-DENABLE_PREFETCH -DLIBSAIS_OPENMP

# Profiling (--profile stage instrumentation) is a COMPILE-TIME opt-in. The
# default build omits it entirely (no --profile option, zero runtime overhead;
# sp_enabled() folds to a compile-time 0 and the hooks vanish). Build with
# `make STAGE_PROF=1` to compile in the real stage_prof implementation and
# expose --profile. (Distinct from the PGO `profile-build` target below.)
ifeq ($(strip $(STAGE_PROF)),1)
    CPPFLAGS += -DSTAGE_PROF=1
endif

# Drop any optimization level (-O0/-O1/-O2/-O3/-Os/-Og/-Ofast) and -DNDEBUG from
# CPPFLAGS.
# The aligner's own compile rules (.cpp.o, .c.o, the per-tier kernel rules) and
# the bwa-mem3 link put $(CPPFLAGS) after $(CXXFLAGS), $(BASE_CXXFLAGS) or
# $(SRC_CFLAGS), and the compiler takes the last -O it sees, so an -O in CPPFLAGS
# would replace the -O3 those set (and the sanitizers' -O1 and COVERAGE_OPT), on
# the compile lines and, with LTO, on the link line that drives LTO code
# generation. conda-forge's compiler activation exports
# CPPFLAGS="-DNDEBUG -D_FORTIFY_SOURCE=2 -O2", so a conda/bioconda build would
# otherwise compile the aligner, including the SIMD kernels, at -O2. An -O level
# is not a preprocessor flag; to change the optimization level, use
# EXTRA_CXXFLAGS (C++) or EXTRA_CFLAGS (C), which come after -O3.
# -DNDEBUG is removed too (only the single-token spellings -DNDEBUG and
# -DNDEBUG=<v>; a two-token `-D NDEBUG` is not matched): conda's CPPFLAGS
# defines it, which would compile every plain assert() out of a packaged build.
# No target here defines NDEBUG, and the sources rely on plain asserts being
# live in every build without an explicit -DNDEBUG opt-out (see
# test/regression/ndebug_gate_lint.sh). To build
# bwa-mem3's own sources without them deliberately, pass
# `make EXTRA_CXXFLAGS=-DNDEBUG` (and EXTRA_CFLAGS=-DNDEBUG for the C sources),
# which this filter does not touch and the PGO/LTO targets forward.
# The filter runs unconditionally, after the last `CPPFLAGS +=` above. A
# command-line CPPFLAGS needs `override` to be rewritten (and then, as before,
# replaces every `CPPFLAGS +=` above), and `export` so the recursive makes still
# get it: the override drops the export a command-line variable otherwise has,
# and lto-build clears MAKEFLAGS / MAKEOVERRIDES, which leaves the environment
# as its sub-make's only source. An environment or makefile value is rewritten
# in place and stays exported to the recursive makes.
ifeq ($(origin CPPFLAGS),command line)
    override CPPFLAGS := $(filter-out -O% -DNDEBUG -DNDEBUG=%,$(CPPFLAGS))
    export CPPFLAGS
else
    CPPFLAGS := $(filter-out -O% -DNDEBUG -DNDEBUG=%,$(CPPFLAGS))
endif

# Version string for `bwa-mem3 version` and the @PG VN: field. The single
# source of truth is `version.txt` (rewritten by release-please on each
# release). The logic of "base version + optional dev suffix"
# lives in `scripts/version.sh` rather than an inline `$(shell ...)` so
# the multi-line case statement can stay readable and is independently
# testable. Builds whose source root is not the top level of a git
# repository of its own (a release tarball) get the bare base version;
# checkouts past or dirty at the tag get an informational dev suffix.
VERSION_STRING := $(shell scripts/version.sh)
# One path per line so adding or removing a single -I against this list
# is a one-line diff that never overlaps with edits to adjacent lines
# (e.g. the VERSION_STRING block above).
INCLUDES += -Isrc
INCLUDES += -Iext/htslib
INCLUDES += -Iext/libsais/include
ifeq ($(USE_MIMALLOC),1)
    INCLUDES += -Iext/mimalloc/include
endif

# libdeflate: used directly by src/fast_reader.c for BGZF block decode. htslib
# already links -ldeflate transitively; we add the <libdeflate.h> include path
# here. On macOS it lives under the Homebrew prefix, resolved dynamically
# (mirrors the libomp prefix detection below) so the build works on both Apple
# Silicon (/opt/homebrew) and Intel (/usr/local) hosts rather than hardcoding one.
ifeq ($(UNAME_S),Darwin)
    # Each *_PREFIX below is set in two steps so brew runs once per make: ?= keeps
    # an environment or command-line override but is recursive, so on its own it
    # reruns $(shell) at every reference; the := then pins the value.
    LIBDEFLATE_PREFIX ?= $(shell brew --prefix libdeflate 2>/dev/null)
    LIBDEFLATE_PREFIX := $(LIBDEFLATE_PREFIX)
    INCLUDES += -I$(LIBDEFLATE_PREFIX)/include
endif

# zlib-ng: src/fast_reader.c uses its native (zng_*) streaming inflate for the
# plain-gzip path (SIMD, ~2.3x stock zlib on both x86 and arm64). The native API
# (zng_* symbols, <zlib-ng.h>) => no symbol clash with the system zlib that
# htslib / the legacy gzFile reader still use.
#
# Vendored under ext/zlib-ng (git submodule, pinned to a zlib-ng release) and
# built as a static archive (libz-ng.a with zng_* symbols) via its own CMake
# system -- the same integration pattern as ext/mimalloc -- so the Batch/CI
# fleet does NOT depend on a host zlib-ng package. ZLIB_COMPAT=OFF keeps the
# zng_* names; BUILD_SHARED_LIBS=OFF yields the static archive.
#
# ZLIBNG_USE_VENDORED=1 (default) builds and links the vendored copy. Set it to
# 0 to fall back to a host-installed zlib-ng (Homebrew on macOS, system package
# on Linux) -- handy for dev hosts that already have it, mirroring how libdeflate
# is resolved on macOS.
ZLIBNG_USE_VENDORED ?= 1

ZLIBNG_SRC   = ext/zlib-ng
ZLIBNG_BUILD = $(ZLIBNG_SRC)/build
ZLIBNG_LIB   = $(ZLIBNG_BUILD)/libz-ng.a
# Static, native (non-zlib-compat) build with tests off. Matches mimalloc's
# CMAKE_BUILD_TYPE=Release static integration.
# ZLIB_ENABLE_TESTS=OFF skips the example/infcover/etc. test executables;
# ZLIBNG_ENABLE_TESTS / WITH_GTEST turn off the API + gtest suites. We only
# need libz-ng.a and the generated headers.
ZLIBNG_CMAKE_FLAGS = -DZLIB_COMPAT=OFF -DBUILD_SHARED_LIBS=OFF \
                     -DZLIB_ENABLE_TESTS=OFF -DZLIBNG_ENABLE_TESTS=OFF \
                     -DWITH_GTEST=OFF \
                     -DCMAKE_BUILD_TYPE=Release -DCMAKE_POSITION_INDEPENDENT_CODE=ON

ifeq ($(ZLIBNG_USE_VENDORED),1)
    # zlib-ng.h ships in the source root and #includes zconf-ng.h /
    # zlib_name_mangling-ng.h, which CMake GENERATES into the build dir -- so
    # both paths are needed on the include line.
    INCLUDES += -I$(ZLIBNG_SRC) -I$(ZLIBNG_BUILD)
else ifeq ($(UNAME_S),Darwin)
    ZLIBNG_PREFIX ?= $(shell brew --prefix zlib-ng 2>/dev/null)
    ZLIBNG_PREFIX := $(ZLIBNG_PREFIX)
    INCLUDES += -I$(ZLIBNG_PREFIX)/include
endif

# libsais (pinned in ext/libsais; see submodule SHA): linear-time suffix
# array / BWT construction via SA-IS. Compiled with OpenMP so
# libsais_gsa_omp can run parallel induced-sorting. libomp is already a
# link dep of bwa-mem3's alignment paths; no new dep.
LIBSAIS_DIR    = ext/libsais
LIBSAIS_OBJS   = $(LIBSAIS_DIR)/src/libsais.o $(LIBSAIS_DIR)/src/libsais64.o
LIBSAIS_CFLAGS = -O3 -std=c99 -DLIBSAIS_OPENMP -I$(LIBSAIS_DIR)/include
ifeq ($(UNAME_S),Darwin)
    # Resolve at parse time but defer the missing-libomp error until the
    # libsais recipe actually runs, so `make clean`, `make print-mimalloc-config`,
    # etc. still work on hosts without libomp installed. The check below in
    # the libsais pattern rule produces the actionable hint when needed.
    LIBOMP_PREFIX ?= $(shell brew --prefix libomp 2>/dev/null)
    LIBOMP_PREFIX := $(LIBOMP_PREFIX)
    LIBSAIS_OPENMP_CFLAGS = -Xpreprocessor -fopenmp -I$(LIBOMP_PREFIX)/include
    LIBSAIS_OPENMP_LIBS   = -L$(LIBOMP_PREFIX)/lib -lomp
else
    LIBSAIS_OPENMP_CFLAGS = -fopenmp
    LIBSAIS_OPENMP_LIBS   = -fopenmp
endif

# Same one-per-line shape as INCLUDES above. -L/-l pairs that name a
# specific library stay grouped (search path + lib are a unit), so
# adding or removing a dep is still a one-line diff.
LIBS  = -lpthread
LIBS += -lm
LIBS += -lz
LIBS += -L. -lbwa
LIBS += -Lext/htslib -lhts
LIBS += $(LIBSAIS_OPENMP_LIBS)
LIBS += $(STATIC_GCC)
LIBS += $(LIBS_EXTRA)
# libdeflate is a direct dependency of src/fast_reader.c (BGZF block decode).
ifeq ($(UNAME_S),Darwin)
    LIBS += -L$(LIBDEFLATE_PREFIX)/lib -ldeflate
else
    LIBS += -ldeflate
endif
# zlib-ng: direct dependency of src/fast_reader.c (streaming plain-gzip inflate).
# Vendored static archive by default; host package as an opt-out fallback.
ifeq ($(ZLIBNG_USE_VENDORED),1)
    LIBS += $(ZLIBNG_LIB)
else ifeq ($(UNAME_S),Darwin)
    LIBS += -L$(ZLIBNG_PREFIX)/lib -lz-ng
else
    LIBS += -lz-ng
endif
# Pull in htslib's transitive deps (-ldeflate when libdeflate is detected,
# bzlib / lzma / curl when those features are enabled) from the generated
# htslib_static.mk -- the same mechanism samtools uses (samtools'
# config.mk.in pulls in both static_LIBS and static_LDFLAGS).
#
# Without this, any htslib configure feature that auto-detects on the
# host -- notably libdeflate on Debian/Ubuntu where libdeflate-dev is
# the default install -- gives libhts.a unresolved symbols that fail
# the bwa-mem3 link step.
#
# Mechanism (subtle): on a clean tree, htslib_static.mk doesn't exist
# at parse time, so `-include` silently skips it. To populate
# HTSLIB_static_LIBS / HTSLIB_static_LDFLAGS in time for the link
# recipe we rely on GNU Make's "remade-makefiles" restart loop, which
# only fires when the include file is itself a target with a non-empty
# recipe in this Makefile. The rule is declared next to the `$(HTS_LIB)`
# recipe further down (where HTS_LIB is in scope and the build-time
# concerns sit together); the `@:` recipe there is required -- a
# prereq-only rule does NOT trigger restart.
-include ext/htslib/htslib_static.mk
LIBS    += $(HTSLIB_static_LIBS)
LDFLAGS += $(HTSLIB_static_LDFLAGS)
# Non-kernel objects: always compiled once at the baseline ISA and linked into
# libbwa.a on every build (arm64 and x86 alike). The objects of a run split
# over several processes -- src/offset_writer.o and src/text_chunks.o (the
# offset writer and the buffer list it writes from), src/cohort_sink.o (the
# in-memory SAM text stream), src/cohort_coord.o (the coordinator),
# src/cohort_border.o (the batch-border search), src/read_source.o (the
# segment byte source), src/bgzf_block_walk.o (the BGZF block map a byte
# source enters a BGZF input by), src/cohort_engine.o (the rank side) and
# src/mem_dist_local.o (the test-only single-process driver, empty unless
# TESTING_BUILD=1), src/dist_fingerprint.o (what the processes of a split
# run compare before they start) and src/mpi_mem_util.o / src/mpi_tmp_util.o (the MPI driver's
# MPI-free parts) -- are reached from main_mem only through g_mem_dist (or,
# for the last, only from bwa-mem3.mpi's driver), which
# an ordinary build never sets, so the linker leaves them out of the default
# binary (test/regression/dist_objects_unlinked.sh checks it with nm). They are
# in the library for the unit tests, which link libbwa.a, and a TESTING_BUILD=1
# binary links them through the test-only driver.
OBJS=		src/fastmap.o src/bwtindex.o src/utils.o src/kthread.o \
			src/kstring.o src/bntseq.o src/bwamem.o src/seed_order.o src/profiling.o \
			src/compat_target.o \
			src/FMI_search.o src/fmi_seed_api.o src/read_index_ele.o src/bwamem_pair.o src/bwa.o src/cigar_cert.o \
			src/bwamem_extra.o src/kopen.o src/bam_writer.o src/hts_output.o src/meth_bam.o \
			src/meth_xm.o src/meth_opts.o src/meth_model.o \
			src/packed_text.o src/fm_index_writer.o src/index_prelude.o \
			src/system.o src/libsais_build.o src/blockbwt.o \
			src/bwa_shm.o src/bwa_hugepages.o src/bwa_thp.o src/bwa_sparse_buf.o src/simd_dispatch.o \
			src/fast_reader.o src/fast_reader_bseq.o src/fr_fastq.o src/stage_prof.o src/fatal_exit.o \
			src/gzip_index.o src/gzip_index_cli.o \
			src/smem_dedup.o src/lockstep_width.o src/read_memo.o src/rescue_band.o \
			src/rescue_band_avx512.o src/alt_lift.o src/pestat.o src/pestat_file.o \
			src/fastq_list.o src/offset_writer.o src/text_chunks.o src/cohort_sink.o \
			src/cohort_coord.o src/cohort_border.o src/read_source.o src/bgzf_block_walk.o src/cohort_engine.o \
			src/mem_dist_local.o src/dist_fingerprint.o src/mpi_mem_util.o src/mpi_tmp_util.o

# Kernel TUs (bandedSWA, kswv, ksw, sam_encode) are compiled per-tier on x86
# and linked directly via KERNEL_TIER_OBJS_LINK. The dispatch wrappers in
# simd_dispatch.cpp provide the unmangled entry points. On arm64 there is only
# one tier (NEON, unmangled), so the baseline objects ARE the only copies.
# On x86, the baseline (unsuffixed) objects provide the concrete kswv/ksw/etc.
# class bodies needed by test binaries (e.g. kswv_nrow_zero_test) that
# instantiate these classes directly rather than going through the dispatcher.
KERNEL_BASELINE_OBJS = src/bandedSWA.o src/kswv.o src/ksw.o src/sam_encode.o
OBJS += $(KERNEL_BASELINE_OBJS)
BWA_LIB=    libbwa.a
HTS_LIB=    ext/htslib/libhts.a

# Standalone test binaries this Makefile builds and links itself, named once so
# .PHONY, `test:`, `clean` and the object list below all derive from one place.
# (The doctest suites under test/unit and test/integration are built by
# test/Makefile instead.) A name missing from this list would silently lose its
# generated header dependencies, so there must be exactly one copy of it.
STANDALONE_TESTS = kswv_nrow_zero_test kswv_freed_cell_test \
                   bandedswa_padding_test bandedswa_highzdrop_seed_test \
                   bandedswa_high_h0_zdrop_test bandedswa_negative_h0_test \
                   shm_section_find_test \
                   shm_pack_round_trip_test shm_lock_destroy_test \
                   shm_stage_test shm_seed_jump_test shm_span_alloc_test shm_thp_advise_test \
                   shm_fallback_layout_test \
                   kt_for_pool_test bns_zero_calloc_test meth_restore_order_test \
                   index_load_timing_test \
                   err_fgets_eof_test \
                   kernel_padded_lane_uninit_test bam_rec_scratch_test \
                   detect_sa_compx_test nst_nt4_decode_test \
                   read_arena_overflow_test packed_text_neg_nbases_test \
                   packed_text_overflow_nbases_test \
                   mem_gen_alt_zero_calloc_test srtgg_grow_multi_test \
                   kopen_pipe_status_test cli_arg_safety_test sidecar_oom_test \
                   pwrite_all_status_test x86_soa_pack_test
STANDALONE_TEST_OBJS = $(STANDALONE_TESTS:%=test/%.o)

# The shm pack/stage/seed/span-allocation/THP tests below are excluded
# from `test:` because they need a phiX index: test/run_unit_tests.sh runs them
# after test/shm_pack_round_trip_test.sh has built it.
STANDALONE_TESTS_IN_TEST_TARGET = $(filter-out shm_pack_round_trip_test shm_stage_test shm_seed_jump_test shm_span_alloc_test shm_thp_advise_test,$(STANDALONE_TESTS))

# Scalar extensions every AVX2 CPU has (Haswell 2013+, every Zen): BMI1/BMI2
# (andn, shlx/shrx, bzhi, ...), LZCNT, MOVBE and POPCNT. The avx2 and avx512bw
# tiers (the non-kernel TUs and the kernels) are built with them, and the
# start-up host check (simd_dispatch.cpp) requires them for those tiers, so a VM
# that exposes AVX2 but masks BMI is refused cleanly. The sse41/sse42/avx kernel
# tiers keep their plain baseline. No FMA: it would let the compiler contract
# floating-point a*b+c and change output.
X86_SCALAR_EXT_FLAGS = -mbmi -mbmi2 -mlzcnt -mmovbe -mpopcnt

# Architecture-specific builds (x86 only, ARM uses default from above)
ifeq ($(IS_ARM),)
# Pre-AVX2 x86 tiers (sse41/sse42/avx) were retired: the batched mate-rescue
# kernels require AVX2+, and the scalar (pre-AVX2) mate-rescue fallback was
# removed. Building one now would link the SSE kswv exit() stubs and abort at
# runtime, so refuse it at configure time with a clear message.
ifneq ($(filter $(arch),sse41 sse42 avx),)
    $(error arch=$(arch) is no longer supported: batched mate-rescue needs AVX2+ (the pre-AVX2 scalar path was removed); build with arch=avx2 [default], avx512bw, or arm64)
else ifeq ($(arch),avx2)
	ifeq ($(CXX), icpc)
		ARCH_FLAGS=-march=core-avx2 #-xCORE-AVX2
	else
		ARCH_FLAGS=-mavx2 $(X86_SCALAR_EXT_FLAGS)
	endif
else ifeq ($(arch),avx512)
	# Legacy alias for arch=avx512bw (preserved for backward compat with
	# pre-PR #16 invocations). Keep flags identical to the avx512bw branch
	# below — including the -mprefer-vector-width=256 / -qopt-zmm-usage=low
	# autovec cap. See the avx512bw branch for the rationale.
	ifeq ($(CXX), icpc)
		ARCH_FLAGS=-xCORE-AVX512 -qopt-zmm-usage=low
	else
		ARCH_FLAGS=-mavx512f -mavx512bw -mprefer-vector-width=256 $(X86_SCALAR_EXT_FLAGS)
	endif
else ifeq ($(arch),avx512bw)
	# Explicit BW target: double the lane width vs AVX2 (64x8-bit / 32x16-bit).
	# AVX-512BW implies AVX-512F; -mavx512bw alone enables BW+F on gcc/clang
	# but we list both flags for clarity.
	#
	# -mprefer-vector-width=256 (gcc/clang) / -qopt-zmm-usage=low (icpc):
	# keep AVX-512BW *capabilities* available (32 zmm registers, mask
	# registers, byte/word lane permutes, gather/scatter) but cap the
	# auto-vectorizer's preferred SIMD width at 256-bit. Two effects:
	#   1. AMD Zen 4 (c7a / Genoa) splits 512-bit AVX-512 ops into
	#      2x 256-bit µops per op. For short-trip-count auto-vec loops
	#      that's a regression — 2x latency without amortizing the
	#      reduced iteration count, plus more I-cache pressure. Capping
	#      at 256-bit keeps the compiler from widening those loops.
	#   2. Intel Sapphire Rapids (c7i / m7i) has native 512-bit
	#      execution but pays a ~3-5% AVX-512 frequency downclock under
	#      sustained heavy use, plus AVX-512↔AVX2 transition penalties
	#      when non-kernel TUs running 512-bit code call into
	#      explicitly-256-bit kernel TUs. Capping at 256-bit avoids
	#      both.
	# Empirical: c7a wgs-5M shm-warmed -4.4% wall vs avx2 baseline
	# (vanilla avx512bw was -2.2%, the cap adds another 2% on top).
	# c7i wgs-5M is a wash either way (-0.7%). The hand-tuned 512-bit
	# kernel TUs are unaffected — they use intrinsics, not auto-vec.
	# Canonical mitigation per FFmpeg, libvpx, ISPC docs.
	ifeq ($(CXX), icpc)
		ARCH_FLAGS=-xCORE-AVX512 -qopt-zmm-usage=low
	else
		ARCH_FLAGS=-mavx512f -mavx512bw -mprefer-vector-width=256 $(X86_SCALAR_EXT_FLAGS)
	endif
else ifeq ($(arch),native)
	ARCH_FLAGS=-march=native
	ARCH_CHECK_AVX2=1
else ifneq ($(arch),)
# To provide a different architecture flag like -march=core-avx2.
	ARCH_FLAGS=$(arch)
	ARCH_CHECK_AVX2=1
else
myall:single
DEFAULT_BUILD_GOAL = myall
endif
# arch=native and raw custom arch flags bypass the named-tier floor guard above,
# so a sub-AVX2 selection (arch=-msse4.1, or arch=native on a pre-AVX2 build
# host) would compile a build whose host-floor precheck accepts a sub-AVX2 host
# and then dispatch batched mate-rescue into the SSE-only kswv exit() stubs. The
# named avx2/avx512bw branches are known-good and the default build floors its
# non-kernel TUs via BASELINE_ARCH, so probe only these two escape hatches:
# refuse any selected ARCH_FLAGS that does not define __AVX2__.
# Probe from a plain x86-64 baseline, as KERNEL_FLAGS_* do: some toolchains
# (e.g. Ubuntu 26.04's gcc) default to x86-64-v3, and -m flags only add to that
# default, so `-msse4.1` alone would still define __AVX2__ and slip past the
# guard. The last -march wins, so arch=native and a raw -march=... still select
# their own ISA.
ifeq ($(ARCH_CHECK_AVX2),1)
    ARCH_DEFINES_AVX2 := $(shell $(CXX) -march=x86-64 $(ARCH_FLAGS) -dM -E -x c++ /dev/null 2>/dev/null | grep -c '__AVX2__')
    ifneq ($(ARCH_DEFINES_AVX2),1)
        $(error arch=$(arch) does not enable AVX2: batched mate-rescue needs AVX2+ (the pre-AVX2 scalar path was removed); build with arch=avx2 [default], avx512bw, arm64, or a custom flag that enables AVX2)
    endif
endif
endif

# ARM64/Apple Silicon single-binary build
ifneq ($(IS_ARM),)
ifeq ($(arch),arm64)
    ARCH_FLAGS = -DAPPLE_SILICON=1
else ifeq ($(arch),)
myall:arm64
DEFAULT_BUILD_GOAL = myall
endif
endif

# State the default goal instead of inheriting "first target of the first rule".
# `myall` gets a rule only in the two no-`arch=` cases above; with `arch=` set on
# x86 — what CI's `make arch=avx2 CXX=g++ USE_MIMALLOC=1` does, and what `single:`
# recurses with — there is no myall rule, so the goal fell through to whatever
# rule came next. That was `all:` by luck of ordering, and adding any rule above
# it silently retargeted every bare `make`: the objects-depend-on-$(FLAGS_STAMP)
# rule below made the default goal `src/fastmap.o`, so the build compiled one
# object, exited 0, and left no binary at all.
DEFAULT_BUILD_GOAL ?= all
.DEFAULT_GOAL := $(DEFAULT_BUILD_GOAL)

# x86: start the functions the compiler emits for bwa-mem3's own C and C++ TUs
# on a 64-byte boundary (CXXFLAGS, SRC_CFLAGS and the per-tier kernels'
# BASE_CXXFLAGS, so the test objects built from those flag sets get it too;
# libsais and the vendored libraries keep their own flags). The exceptions are
# the few functions the compiler makes itself (static-initializer, TLS-init and
# OpenMP reduction thunks), which keep the default.
#
# The hot SIMD kernels' loops are sensitive to their phase against 64-byte fetch
# blocks, and at the default 16-byte function alignment that phase follows link
# order, so a commit that only grows an unrelated function can move a kernel
# and change its speed with byte-identical instructions. Measured on a Zen 3
# host (EPYC 7R13, AVX2 tier, clang 19.1.7, hg38, 5M-pair WGS slice, -t 16): a
# change confined to the seeding code moved the AVX2 mate-rescue kernel from a
# 64-byte-aligned start to 32 mod 64, and mate rescue took 7% more time (0.6%
# more whole-run CPU); with this flag on both builds the difference was gone.
# With the flag a function's address still moves when earlier code grows, but
# only in 64-byte steps, so its phase within a 64-byte block stays the same.
# The flag covers every function, not only the kernel TUs, because the hot
# non-kernel functions (seeding, chaining, SAM formatting) shift with link
# order the same way. Code placement only: the instructions are unchanged.
# arm64 keeps the default alignment.
#
# The flag against no flag was A/B'd on the same host on each x86 tier (Zen 4
# AVX-512BW and forced AVX2, Sapphire Rapids AVX-512BW, Zen 3 AVX2; clang
# 19.1.7, hg38 5M-read WGS runs): whole-run CPU moved by less than 0.4% on Zen
# 4 and Sapphire Rapids, about the size of the identical-binary A/A, and on Zen
# 3 three runs disagreed (-0.6% to +0.7% paired-end; one --meth run +1.5%).
#
# `make CODE_ALIGN_FLAGS=` builds with the compiler's default alignment. A
# command-line CXXFLAGS replaces the flag for the non-kernel C++ TUs, as it
# does their -O3.
CODE_ALIGN_FLAGS := $(if $(IS_ARM),,-falign-functions=64)

CXXFLAGS+=	-g -O3 -std=gnu++14 -fpermissive $(ARCH_FLAGS) $(CODE_ALIGN_FLAGS) $(ASAN_FLAGS) $(LIBSAIS_OPENMP_CFLAGS) $(EXTRA_CXXFLAGS) #-Wall ##-xSSE2

# The C TUs in $(OBJS) (src/fast_reader*.c, src/fr_fastq.c: the FASTQ reader;
# src/blockbwt.c: the batched suffix sort) get the C++ TUs' -g -O3 and
# $(ARCH_FLAGS). Outside sanitizer builds nothing else gives CFLAGS an -O level,
# so without this they built at the compiler default -O0. SRC_CFLAGS follows
# $(CFLAGS) on the .c.o line, so this -O3 wins over an -O level in CFLAGS, from
# the environment or the command line (a command-line CXXFLAGS, by contrast,
# replaces the C++ -O3). $(ASAN_FLAGS) keeps sanitizer builds at their -O1. To
# change these flags, e.g. to debug at -O0, use EXTRA_CFLAGS, which comes last.
#
# COVERAGE=1 augments these flags below, as it does for the C++ TUs.
# EXTRA_CXXFLAGS, which carries the PGO and legacy lto-build flags, is C++ only.
# libsais is not compiled by .c.o and keeps LIBSAIS_CFLAGS.
SRC_CFLAGS = -g -O3 $(ARCH_FLAGS) $(CODE_ALIGN_FLAGS) $(ASAN_FLAGS) $(EXTRA_CFLAGS)

# CXXFLAGS used for per-tier kernel TU compilation. Must NOT contain any
# -m... ISA flag — each per-tier rule appends the right one.
BASE_CXXFLAGS = -g -O3 -std=gnu++14 -fpermissive $(CODE_ALIGN_FLAGS) $(ASAN_FLAGS) $(LIBSAIS_OPENMP_CFLAGS) $(EXTRA_CXXFLAGS)

# Header-dependency generation. Every compile emits a sidecar .d listing the
# headers that TU actually included, which is `-include`d at the bottom of this
# file so a header edit rebuilds exactly the objects that read it.
#
# -MP adds a phony target for each header so a *deleted* header does not wedge
# the build with "No rule to make target". -MMD (not -MD) skips system headers,
# which never change under us and would triple the size of every .d.
#
# This replaces a `makedepend` block that was regenerated by hand and listed
# nothing for test/*.o or for four src TUs, letting an incremental build link
# objects compiled against different layouts of the same struct. test/Makefile
# generates dependencies this way for its framework/unit/integration objects,
# though its legacy per-binary rules still carry a hand-maintained list.
DEPFLAGS = -MMD -MP

# Reset the compiler's default ISA before enabling each tier. Some toolchains
# default to x86-64-v3; -msse4.1 alone does not disable that baseline's AVX2.
KERNEL_FLAGS_sse41    = -march=x86-64 -msse4.1
KERNEL_FLAGS_sse42    = -march=x86-64 -msse4.2 -mpopcnt
KERNEL_FLAGS_avx      = -march=x86-64 -mavx -mpopcnt
KERNEL_FLAGS_avx2     = -march=x86-64 -mavx -mavx2 $(X86_SCALAR_EXT_FLAGS)
# The avx512bw kernels also get VL and DQ (128/256-bit EVEX forms, 16 more vector registers,
# mask ops on the narrower widths): every CPU with AVX-512BW has both (Skylake-SP onward, Zen 4),
# and the dispatcher (bwamem3_x86_kernel_tier in src/simd_dispatch.cpp) requires all three
# before it picks this tier. Only the kernel objects get them: the arch=avx512bw ARCH_FLAGS
# (the non-kernel code) stay at F and BW (plus X86_SCALAR_EXT_FLAGS), and that build's host-floor
# check asks for BW and the scalar extensions only.
KERNEL_FLAGS_avx512bw = -march=x86-64 -mavx -mavx2 -mavx512f -mavx512bw -mavx512vl -mavx512dq $(X86_SCALAR_EXT_FLAGS)

# Source files compiled at every tier on x86_64.
KERNEL_SRCS = src/bandedSWA.cpp src/kswv.cpp src/ksw.cpp src/sam_encode.cpp

# All per-tier kernel objects. On x86_64 these are 5 tiers × 4 kernel TUs = 20 .o files.
ifneq ($(IS_ARM),)
    # arm64: single unsuffixed build (KERNEL_VARIANT unset). Already in $(OBJS).
    KERNEL_TIER_OBJS =
else
    KERNEL_TIER_OBJS = \
        $(patsubst src/%.cpp,src/%.sse41.o,$(KERNEL_SRCS)) \
        $(patsubst src/%.cpp,src/%.sse42.o,$(KERNEL_SRCS)) \
        $(patsubst src/%.cpp,src/%.avx.o,$(KERNEL_SRCS)) \
        $(patsubst src/%.cpp,src/%.avx2.o,$(KERNEL_SRCS)) \
        $(patsubst src/%.cpp,src/%.avx512bw.o,$(KERNEL_SRCS))
endif

# COVERAGE=1 augments CXXFLAGS/BASE_CXXFLAGS/SRC_CFLAGS/LDFLAGS with --coverage and
# overrides -O3 with $(COVERAGE_OPT). Not part of any shipped binary.
#
# COVERAGE_OPT defaults to -O0, so gcov line numbers correspond 1:1 with source
# (the usual choice when reading a local report line by line). The CI `coverage`
# job sets COVERAGE_OPT=-O1, which runs the instrumented tests faster; gcc
# supports --coverage at any -O level. The cost is attribution detail, not
# correctness: -O1 inlines static functions called once
# (-finline-functions-called-once) and merges or drops some lines, so a few
# lines and small functions are reported under their caller or not at all.
# test/Makefile reads the same knob.
#
# BASE_CXXFLAGS has to be augmented too, not just CXXFLAGS: the per-tier kernel
# objects ($(KERNEL_TIER_OBJS) — bandedSWA/kswv/ksw/sam_encode at every tier),
# the native kernel objects and the standalone test objects all compile with
# BASE_CXXFLAGS, so with CXXFLAGS alone the SW kernels report no coverage at
# all. $(COVERAGE_OPT)/--coverage are not -m... ISA flags, so the per-tier
# rules can still append their own.
#
# -DBWA_GCOV_DUMP makes err_fatal_quick (src/fatal_exit.c) write the counters
# itself before its _exit, which skips the destructor libgcov writes them from.
COVERAGE_OPT ?= -O0
COVERAGE_FLAGS = $(COVERAGE_OPT) --coverage -DBWA_GCOV_DUMP
ifneq ($(COVERAGE),)
    CXXFLAGS      += $(COVERAGE_FLAGS)
    BASE_CXXFLAGS += $(COVERAGE_FLAGS)
    SRC_CFLAGS    += $(COVERAGE_FLAGS)
    LDFLAGS       += --coverage
endif

# Link-time optimization (LTO). LTO=auto (default) | full | thin | off.
#
# The default build links the bwa-mem3 binary with clang full LTO, which measured
# 1.7-3.5% lower wall and CPU time than a plain -O3 build, and 0.3-0.9% lower
# wall time than ThinLTO (see docs/src/developer-guide/building.md). The gain is
# cross-file inlining of the glue code around the SIMD kernels (seeding,
# chaining, the extension driver, paired-end post-processing).
#
# Only the objects that go into the binary are compiled for LTO (LTO_CFLAGS on
# the .cpp.o / .c.o / per-tier / libsais rules), and only the two link recipes
# that produce the binary ($(EXE) and all-single) link with LTO (LTO_LDFLAGS).
# The objects are fat LTO objects (-ffat-lto-objects): each .o carries native
# code plus the bitcode the LTO link reads. So libbwa.a stays an ordinary static
# archive for every other consumer (the standalone tests below, the doctest
# suites in test/Makefile, out-of-tree harnesses that link it): their ordinary
# links just use the native code, and no test binary pays for an LTO link.
# The probe checks that AR (default: ar) preserves this contract: an installed
# binutils LTO plugin can be incompatible with the compiler's bitcode. Override
# AR with a compatible archiver when necessary.
#
# LTO=auto turns LTO on only where it is known to work, and builds without it
# otherwise, so a toolchain without LTO support still builds:
#   - $(CXX) and $(CC) are clang on an ELF target, and a probe compiles C/C++
#     fat objects, archives them with AR, and links both an ordinary consumer
#     and one with -flto=full -ffat-lto-objects -fuse-ld=lld (clang >= 18 and
#     ld.lld installed). The probe links the system libraries the real link
#     uses (-lpthread -lm -lz -ldeflate, OpenMP, htslib's static deps once
#     htslib is configured), because lld, unlike ld.bfd, has no built-in
#     search path: a library only ld.bfd would find (e.g. libdeflate built
#     from source into /usr/local/lib64 on Amazon Linux 2023) would otherwise
#     fail the real link. When the probe link fails, it is retried with
#     ld.bfd's own search directories (SEARCH_DIR in `ld.bfd --verbose`)
#     passed as -Wl,-L<dir>, which the driver places after every other -L,
#     so they are searched last, as ld.bfd searches them. If that link
#     succeeds, LTO stays on and the LTO link gets the same flags
#     (BWA_LTO_LIBDIRS). A clang whose probe fails both ways, or a clang CXX
#     with a non-clang CC, gets a NOTE on stderr and a non-LTO build.
#   - GCC: off. Clang is the shipping compiler and GCC LTO is not measured here.
#   - macOS: off. Apple clang has no -ffat-lto-objects for Mach-O.
#   - ASAN=1, MSAN=1, COVERAGE=1: off (instrumented, non-shipping builds).
# LTO=full or LTO=thin force that mode and fail at parse time when it cannot be
# had. LTO=off builds without it. Like the compiler floor, this resolves only
# for goals that build: a clean-only goal leaves LTO off.
#
# The top-level make resolves the mode and exports it as BWA_LTO_MODE (and the
# -L flags the lld link needs as BWA_LTO_LIBDIRS) so the recursive makes
# (single, arm64, all-single) reuse it instead of probing again; a BWA_LTO_MODE
# or BWA_LTO_LIBDIRS inherited from the environment at the top level is ignored
# (and BWA_LTO_LIBDIRS is dropped whenever BWA_LTO_MODE is on the command line).
# lto-build sets it on its inner make's command line to turn this off.
LTO ?= auto
comma := ,
# Exactly one word, and one of the four: a multi-word value ("auto off") would
# otherwise pass a bare $(filter).
LTO_VALID := $(if $(filter 1,$(words $(LTO))),$(filter auto thin full off,$(LTO)))
ifeq ($(LTO_VALID),)
    ifeq ($(origin LTO),environment)
        $(warning LTO='$(LTO)' from the environment is not auto, thin, full or off; ignoring it (LTO=auto))
        override LTO := auto
    else
        $(error LTO must be one of auto, thin, full or off (got '$(LTO)'))
    endif
endif
ifeq ($(origin BWA_LTO_MODE),command line)
    BWA_LTO_RESOLVE :=
    # The mode is given, not resolved: an inherited BWA_LTO_LIBDIRS belongs to
    # some other build (lto-build passes BWA_LTO_MODE=off), so drop it.
    ifneq ($(origin BWA_LTO_LIBDIRS),command line)
        BWA_LTO_LIBDIRS :=
    endif
else ifeq ($(MAKELEVEL),0)
    BWA_LTO_RESOLVE := 1
else ifndef BWA_LTO_MODE
    BWA_LTO_RESOLVE := 1
else
    BWA_LTO_RESOLVE :=
endif
ifeq ($(BWA_LTO_RESOLVE),1)
    BWA_LTO_MODE := off
    BWA_LTO_LIBDIRS :=
    ifneq ($(strip $(ASAN)$(MSAN)$(COVERAGE)),)
        ifneq ($(filter thin full,$(LTO)),)
            $(warning NOTE: LTO=$(LTO) ignored: ASAN, MSAN and COVERAGE builds link without LTO.)
        endif
    else ifeq ($(ENFORCE_COMPILER_FLOOR),1)
    ifneq ($(LTO),off)
        BWA_LTO_WANT := $(if $(filter auto,$(LTO)),full,$(LTO))
        BWA_LTO_CXX_CLANG := $(findstring clang,$(shell $(CXX) --version 2>/dev/null | head -1))
        BWA_LTO_CC_CLANG  := $(findstring clang,$(shell $(CC) --version 2>/dev/null | head -1))
        ifeq ($(UNAME_S),Darwin)
            ifneq ($(LTO),auto)
                $(error LTO=$(LTO) is not supported on macOS (Apple clang has no -ffat-lto-objects); build with LTO=off)
            endif
        else ifeq ($(BWA_LTO_CXX_CLANG)$(BWA_LTO_CC_CLANG),clangclang)
            # Both archive members must be extractable by ordinary consumers
            # and the LTO binary link, using the selected archiver. Match the
            # production compile flags: optimized bitcode can use attributes
            # that an older archive plugin accepts at O0 but rejects at O3.
            BWA_LTO_PROBE_LIBS := -lpthread -lm -lz -ldeflate $(LIBSAIS_OPENMP_LIBS) $(LIBS_EXTRA) \
                $(if $(filter 1,$(ZLIBNG_USE_VENDORED)),,-lz-ng) $(HTSLIB_static_LIBS)
            # Prints `ok` if the plain lld link works. Otherwise, lld may only be
            # missing a library that ld.bfd finds on its built-in path, so the
            # link is retried with ld.bfd's search directories (SEARCH_DIR in
            # `ld.bfd --verbose`, falling back to `ld --verbose`; entries whose
            # path exists and contains only letters, digits or _./+=:-) as
            # `-Wl,-L<dir>`, and `ok` is
            # printed followed by those flags if that works; `retried` if it was
            # tried and failed. `-Wl,-L` rather than `-L`: the clang driver puts
            # it after its own toolchain directories and after the link's own
            # -L flags (-Lext/htslib), so these directories are searched last,
            # as ld.bfd searches them, and never shadow the vendored libraries.
            # A leading `=` is kept: lld resolves it against the sysroot, so a
            # sysroot toolchain searches its own tree, not the build host's.
            BWA_LTO_PROBE := $(shell d=$$(mktemp -d 2>/dev/null) || exit 0; \
                LC_ALL=C; export LC_ALL; \
                trap 'rm -rf "$$d"' EXIT; \
                printf 'int lto_probe_c(void){return 3;}\n' > "$$d/a.c"; \
                printf 'int lto_probe_cpp(){return 4;}\n' > "$$d/b.cpp"; \
                printf 'extern "C" int lto_probe_c(void);\nint lto_probe_cpp();\nint main(){return lto_probe_c()+lto_probe_cpp()-7;}\n' > "$$d/m.cpp"; \
                link() { $(CXX) -flto=$(BWA_LTO_WANT) -ffat-lto-objects -fuse-ld=lld $(LDFLAGS) "$$@" "$$d/m.o" "$$d/libprobe.a" $(BWA_LTO_PROBE_LIBS) -o "$$d/lto" >/dev/null 2>&1; }; \
                if $(CC) $(CFLAGS) $(SRC_CFLAGS) $(CPPFLAGS) -flto=$(BWA_LTO_WANT) -ffat-lto-objects -c "$$d/a.c" -o "$$d/a.o" >/dev/null 2>&1 && \
                   $(CXX) $(CXXFLAGS) $(CPPFLAGS) -flto=$(BWA_LTO_WANT) -ffat-lto-objects -c "$$d/b.cpp" -o "$$d/b.o" >/dev/null 2>&1 && \
                   $(CXX) -c "$$d/m.cpp" -o "$$d/m.o" >/dev/null 2>&1 && \
                   $(AR) rcs "$$d/libprobe.a" "$$d/a.o" "$$d/b.o" >/dev/null && \
                   $(CXX) $(LDFLAGS) "$$d/m.o" "$$d/libprobe.a" $(BWA_LTO_PROBE_LIBS) -o "$$d/native" >/dev/null 2>&1; then \
                    if link; then echo ok; else \
                        sysroot=$$($(CXX) -fuse-ld=lld -\#\#\# $(LDFLAGS) "$$d/m.o" -o "$$d/lto" 2>&1 | \
                            sed -n 's/.*"--sysroot=\([^"]*\)".*/\1/p' | tail -n 1); \
                        dirs=$$({ ld.bfd --verbose || ld --verbose; } 2>/dev/null | \
                            grep -o 'SEARCH_DIR("[^"]*")' | sed -e 's/^SEARCH_DIR("//' -e 's/")$$//' | \
                            while IFS= read -r e; do \
                                case "$$e" in (*[!A-Za-z0-9_./+=:-]*) continue ;; esac; \
                                path=$$e; \
                                case "$$e" in (=*) path="$$sysroot$$(printf '%s' "$$e" | cut -c 2-)" ;; esac; \
                                [ -d "$$path" ] && printf -- '-Wl,-L%s ' "$$e"; \
                            done); \
                        if [ -n "$$dirs" ]; then \
                            if link $$dirs; then echo "ok $$dirs"; else echo retried; fi; \
                        fi; \
                    fi; \
                fi)
            # Said in the NOTE/error only when the retry ran.
            BWA_LTO_RETRIED := $(if $(filter ok retried,$(firstword $(BWA_LTO_PROBE))),$(comma) even with ld.bfd's search directories added)
            ifeq ($(firstword $(BWA_LTO_PROBE)),ok)
                BWA_LTO_MODE := $(BWA_LTO_WANT)
                BWA_LTO_LIBDIRS := $(wordlist 2,$(words $(BWA_LTO_PROBE)),$(BWA_LTO_PROBE))
            else ifeq ($(LTO),auto)
                $(warning NOTE: building without LTO: the fat-object archive probe with CXX=$(CXX) CC=$(CC) AR=$(AR) failed to compile, archive, or link native/LTO consumers$(BWA_LTO_RETRIED). Use a compatible AR and clang/lld toolchain; add missing library directories to LIBRARY_PATH or LDFLAGS=-L...; or set LTO=off.)
            else
                $(error LTO=$(LTO) needs clang with -ffat-lto-objects and ld.lld plus an archive compatible with native/LTO consumers; the probe failed$(BWA_LTO_RETRIED) (CXX=$(CXX) CC=$(CC) AR=$(AR)). Set AR to a compatible archiver, install lld, add missing library directories to LIBRARY_PATH or LDFLAGS=-L..., or build with LTO=off)
            endif
        else ifneq ($(BWA_LTO_CXX_CLANG),)
            ifeq ($(LTO),auto)
                $(warning NOTE: building without LTO: CXX=$(CXX) is clang but CC=$(CC) is not; set CC to the matching clang to build with LTO.)
            else
                $(error LTO=$(LTO) needs clang for both CXX and CC (CXX=$(CXX), CC=$(CC)); build with LTO=off)
            endif
        else ifneq ($(LTO),auto)
            $(error LTO=$(LTO) needs clang for both CXX and CC (CXX=$(CXX), CC=$(CC)); build with LTO=off)
        endif
    endif
    endif
    export BWA_LTO_MODE BWA_LTO_LIBDIRS
endif
ifneq ($(BWA_LTO_MODE),off)
    LTO_CFLAGS  = -flto=$(BWA_LTO_MODE) -ffat-lto-objects
    LTO_LDFLAGS = -flto=$(BWA_LTO_MODE) -ffat-lto-objects -fuse-ld=lld $(BWA_LTO_LIBDIRS)
else
    LTO_CFLAGS  =
    LTO_LDFLAGS =
endif

# Profile-guided optimization from the committed profiles (PGO=auto|on|off).
#
# pgo/<arch>.profdata holds a clang IR-level profile per target architecture
# (x86_64, aarch64), trained with scripts/pgo-train.sh on the default
# multi-tier build of the commit named in pgo/<arch>.meta. With a profile the
# compiler lays out and inlines hot code by measured counts. Output is
# unchanged: PGO moves code, it does not change what the code computes.
#
# PGO=auto (the default) compiles every C++ TU of the binary, the per-tier
# kernel TUs included, except those left unprofiled below (PGO_EXCLUDE), with
# -fprofile-use=pgo/<arch>.profdata only when all of these hold;
# otherwise it builds without PGO, quietly for the first six (builds that never
# had PGO) and with a NOTE on stderr for the last two (a clang build a user
# would expect to get it):
#   - a goal that builds (clean-only goals resolve to off, like LTO);
#   - not ASAN=1, MSAN=1 or COVERAGE=1 (instrumented builds);
#   - neither CXXFLAGS (command line or environment, expanded, so a flag
#     named through a variable counts) nor EXTRA_CXXFLAGS
#     carries a profile flag of its own, in any spelling of PGO_OWN_FLAGS
#     (pgo-generate, pgo-use, or a hand-rolled PGO or AutoFDO build keep their
#     own: the committed profile's -fprofile-use comes later on the compile
#     line and would override it, or clash with a sample profile);
#   - not macOS (the profiles are trained and measured on Linux);
#   - CXX is not Apple clang, and
#   - CXX is clang: the profiles are clang profiles, GCC cannot read them;
#   - the target architecture ($(CXX) -dumpmachine, with the --target or
#     -target of CXXFLAGS (command line or environment) and EXTRA_CXXFLAGS)
#     has a committed profile;
#   - a probe compile with the profile succeeds. A clang older than the one
#     that wrote the profile cannot read its format; the profiles are written
#     with the oldest supported clang ($(CLANG_MIN)), so any supported clang
#     reads them. A newer clang reads them but may match fewer functions (its
#     IR differs); make pgo-check counts the ones it drops.
# PGO=on fails at parse time when any of these does not hold, except macOS,
# which PGO=on allows, and clean-only goals, which never resolve PGO.
# PGO=off builds without it.
#
# A profile older than the source still builds: clang drops the counts of each
# function whose control flow changed since training (a "hash mismatch") and
# compiles it without a profile. Those warnings are silenced in normal builds;
# `make pgo-check` rebuilds with them on and fails when any function's profile
# is stale (see below). PGO_WARN=1 shows them for the objects a build
# recompiles (all of them in a clean build; the flag does not force a rebuild).
#
# The top-level make resolves the mode once and exports it (BWA_PGO_MODE, the
# profile path BWA_PGO_PROFILE and its short id BWA_PGO_ID) to the recursive
# makes, as LTO does. pgo-generate, pgo-use, profile-build and lto-build set
# BWA_PGO_MODE=off on their inner make's command line, as lto-build does for LTO.
#
# PGO_DIR is the directory of committed profiles the default build reads
# (relative, so the checkout path stays off the compile lines). It is not
# PGO_PROFILE_DIR, the raw-profile directory of pgo-generate / pgo-use below.
PGO ?= auto
PGO_DIR ?= pgo
# The user's own profile flags, clang's and GCC's spellings: any of them keeps
# the committed profile off. PGO_OWN_USE_FLAGS, the ones that compile with a
# profile, make `bwa-mem3 version` report `PGO: custom` (see PGO_ID below).
PGO_OWN_FLAGS := -fprofile-% -fno-profile-% -fcs-profile-% -fauto-profile%
PGO_OWN_USE_FLAGS := -fprofile-use% -fprofile-instr-use% -fprofile-sample-use% -fauto-profile%
PGO_VALID := $(if $(filter 1,$(words $(PGO))),$(filter auto on off,$(PGO)))
ifeq ($(PGO_VALID),)
    ifeq ($(origin PGO),environment)
        $(warning PGO='$(PGO)' from the environment is not auto, on or off; ignoring it (PGO=auto))
        override PGO := auto
    else
        $(error PGO must be one of auto, on or off (got '$(PGO)'))
    endif
endif
ifeq ($(origin BWA_PGO_MODE),command line)
    BWA_PGO_RESOLVE :=
else ifeq ($(MAKELEVEL),0)
    BWA_PGO_RESOLVE := 1
else ifndef BWA_PGO_MODE
    BWA_PGO_RESOLVE := 1
else
    BWA_PGO_RESOLVE :=
endif
ifeq ($(BWA_PGO_RESOLVE),1)
    BWA_PGO_MODE := off
    BWA_PGO_PROFILE :=
    BWA_PGO_ID :=
    BWA_PGO_WHY :=
    BWA_PGO_LOUD :=
    ifeq ($(ENFORCE_COMPILER_FLOOR),1)
    ifneq ($(PGO),off)
        BWA_PGO_KIND := $(shell $(CXX) --version 2>/dev/null | head -1)
        # A --target=<t> or -target <t> in CXXFLAGS (command line or
        # environment; the build passes both to clang) or EXTRA_CXXFLAGS picks
        # the target. Only those flags reach the probe, so the Makefile's own
        # -m flags for the host cannot make it fail; a target this compiler
        # rejects falls back to its default target. Each word is joined with
        # the next, so a -target pair is one item, and the items are kept in
        # order: clang takes the last target flag, so the probe must see them
        # in the order the compile lines give them.
        BWA_PGO_WORDS := $(CXXFLAGS) $(EXTRA_CXXFLAGS)
        BWA_PGO_TARGET_FLAGS := $(foreach p,$(join $(BWA_PGO_WORDS),$(addprefix @@,$(wordlist 2,$(words $(BWA_PGO_WORDS)),$(BWA_PGO_WORDS)))),\
            $(if $(filter -target@@%,$(p)),$(subst @@, ,$(p)),$(filter --target=%,$(firstword $(subst @@, ,$(p))))))
        BWA_PGO_ARCH := $(patsubst arm64,aarch64,$(firstword $(subst -, ,$(shell \
            $(CXX) -dumpmachine $(BWA_PGO_TARGET_FLAGS) 2>/dev/null || \
            $(CXX) -dumpmachine 2>/dev/null))))
        BWA_PGO_FILE := $(PGO_DIR)/$(BWA_PGO_ARCH).profdata
        ifneq ($(strip $(ASAN)$(MSAN)$(COVERAGE)),)
            BWA_PGO_WHY := ASAN, MSAN and COVERAGE builds are instrumented
        # CXXFLAGS is expanded, as the compile lines expand it, so a profile
        # flag named through a variable counts: a command-line CXXFLAGS is the
        # user's text, an environment one that text plus the Makefile's `+=`
        # line, whose own flags carry no -fprofile-* (COVERAGE's are refused
        # above).
        else ifneq ($(filter $(PGO_OWN_FLAGS),$(CXXFLAGS) $(EXTRA_CXXFLAGS)),)
            BWA_PGO_WHY := CXXFLAGS or EXTRA_CXXFLAGS already carries its own profile flags ($(filter $(PGO_OWN_FLAGS),$(CXXFLAGS) $(EXTRA_CXXFLAGS)))
        else ifeq ($(and $(filter auto,$(PGO)),$(filter Darwin,$(UNAME_S))),Darwin)
            BWA_PGO_WHY := the committed profiles are not measured on macOS (PGO=on forces them)
        else ifneq (,$(findstring Apple clang,$(BWA_PGO_KIND)))
            BWA_PGO_WHY := CXX=$(CXX) is Apple clang; the committed profiles are for LLVM clang
        else ifeq (,$(findstring clang,$(BWA_PGO_KIND)))
            BWA_PGO_WHY := CXX=$(CXX) is not clang; the committed profiles are clang profiles
        else ifeq (,$(wildcard $(BWA_PGO_FILE)))
            BWA_PGO_WHY := no committed profile for target $(or $(BWA_PGO_ARCH),<unknown>) ($(BWA_PGO_FILE))
            BWA_PGO_LOUD := 1
        else
            # Reads the profile the way a real compile does; fails on a profile
            # format this clang cannot read, or a path it cannot open.
            BWA_PGO_PROBE := $(shell printf 'int pgo_probe(int x){return x+1;}\n' | \
                $(CXX) $(BWA_PGO_TARGET_FLAGS) -O1 -fprofile-use='$(BWA_PGO_FILE)' -Wno-backend-plugin -Wno-profile-instr-unprofiled \
                -x c++ -c - -o /dev/null >/dev/null 2>&1 && echo ok)
            ifeq ($(BWA_PGO_PROBE),ok)
                BWA_PGO_MODE := on
                BWA_PGO_PROFILE := $(BWA_PGO_FILE)
                BWA_PGO_ID := $(BWA_PGO_ARCH)-$(shell { sha256sum '$(BWA_PGO_FILE)' 2>/dev/null || shasum -a 256 '$(BWA_PGO_FILE)'; } | cut -c1-12)
            else
                BWA_PGO_WHY := CXX=$(CXX) cannot read $(BWA_PGO_FILE) (written by a newer clang?)
                BWA_PGO_LOUD := 1
            endif
        endif
        ifneq ($(BWA_PGO_WHY),)
            ifeq ($(PGO),on)
                $(error PGO=on but $(BWA_PGO_WHY); build with PGO=auto or PGO=off)
            else ifeq ($(BWA_PGO_LOUD),1)
                $(warning NOTE: building without PGO: $(BWA_PGO_WHY).)
            endif
        endif
    endif
    endif
    export BWA_PGO_MODE BWA_PGO_PROFILE BWA_PGO_ID
endif
# PGO_CXXFLAGS (-fprofile-use) is added by the compile rules of the binary's
# C++ TUs (.cpp.o, the per-tier kernel rules and the AVX-512BW rescue kernel)
# and by the bwa-mem3 link, after CXXFLAGS or BASE_CXXFLAGS, so a command-line
# CXXFLAGS does not drop it; the test objects are compiled without it. The C
# reader TUs are not profiled, matching what was measured.
# PGO_SUBMAKE_CXXFLAGS, next to it on the same lines, carries the flags
# pgo-generate and pgo-use pass their inner make (-fprofile-generate,
# -fprofile-use on the trained profile). They are not passed in EXTRA_CXXFLAGS,
# which reaches the C++ compile lines only through the Makefile's CXXFLAGS:
# with a command-line CXXFLAGS the build would instrument or profile the
# per-tier kernels (BASE_CXXFLAGS) but not the other TUs, nor link the profile
# runtime. Empty in every other build.
PGO_SUBMAKE_CXXFLAGS =
# -Wno-profile-instr-unprofiled: a TU with no functions in the profile (a new
# file) is expected. PGO_WARN=1 shows clang's per-function warnings instead of
# silencing them, including the ones clang hides by default: a stale profile
# for a function in a COMDAT (templates and inline functions on ELF) and a
# function with no profile at all (added or renamed since training).
# PGO_ID names the profile in `bwa-mem3 version`, so the banner follows the
# resolved mode: the committed profile's id, `custom` for a build that compiles
# with a profile of its own (PGO_OWN_USE_FLAGS in CXXFLAGS or EXTRA_CXXFLAGS,
# which turn the committed one off, whatever PGO= says), or empty (`PGO: off`).
# Only src/main.cpp reads it, so PGO_ID_CXXFLAGS is set on src/main.o and
# src/main.mpi.o (the same file built for bwa-mem3.mpi) alone
# (whatever PGO_EXCLUDE says); pgo-use's command-line PGO_ID_CXXFLAGS still
# wins over that.
PGO_WARN_FLAGS = -mllvm -no-pgo-warn-mismatch-comdat-weak=false -mllvm -pgo-warn-missing-function
ifeq ($(BWA_PGO_MODE),on)
    PGO_CXXFLAGS = -fprofile-use=$(BWA_PGO_PROFILE) -Wno-profile-instr-unprofiled \
        $(if $(filter 1,$(PGO_WARN)),$(PGO_WARN_FLAGS),-Wno-backend-plugin)
    PGO_ID = $(BWA_PGO_ID)
else
    PGO_CXXFLAGS =
    PGO_ID = $(if $(filter $(PGO_OWN_USE_FLAGS),$(CXXFLAGS) $(EXTRA_CXXFLAGS)),custom)
endif
PGO_ID_CXXFLAGS =
src/main.o src/main.mpi.o: PGO_ID_CXXFLAGS = $(if $(PGO_ID),-DBWA3_PGO_ID='"$(PGO_ID)"')
# PGO_EXCLUDE: C++ sources compiled without the profile, each as its unsuffixed
# object and, for a kernel source on x86, its per-tier copies. The index writer
# (suffix-array construction) measured slower with its training counts than
# without them, so it is excluded by default. PGO_EXCLUDE= profiles every other
# C++ source (on x86 src/ksw.o and src/sam_encode.o stay unprofiled; see below).
# Each entry must name a C++ source of the binary as src/<name>.cpp: any other
# spelling would match no object and profile the source anyway, so it fails.
# A caller that replaces OBJS on the command line (a test fixture linking
# stand-in objects) is not held to the default, only to an entry it sets.
PGO_EXCLUDE ?= src/fm_index_writer.cpp
ifeq ($(origin PGO_EXCLUDE):$(origin OBJS),file:command line)
    PGO_EXCLUDE_UNKNOWN :=
else
    PGO_EXCLUDE_UNKNOWN := $(filter-out $(wildcard $(patsubst %.o,%.cpp,$(OBJS))) src/main.cpp,$(PGO_EXCLUDE))
endif
ifneq ($(PGO_EXCLUDE_UNKNOWN),)
    $(error PGO_EXCLUDE names no C++ source of the binary: $(PGO_EXCLUDE_UNKNOWN) (spell each as src/<name>.cpp))
endif
PGO_EXCLUDE_OBJS = $(foreach s,$(PGO_EXCLUDE),$(s:.cpp=.o) $(filter $(s:.cpp=).%.o,$(KERNEL_TIER_OBJS)))
ifneq ($(strip $(PGO_EXCLUDE)),)
$(PGO_EXCLUDE_OBJS): PGO_CXXFLAGS =
endif
# x86: the unsuffixed src/ksw.o and src/sam_encode.o are not part of the
# multi-tier binary, where simd_dispatch.cpp defines their entry points under
# the same names as dispatchers to the per-tier copies. The profile records
# under those names are the dispatchers', so each such function would be a
# hash mismatch (counted as stale by make pgo-check). They are compiled
# without the profile.
ifeq ($(IS_ARM),)
src/ksw.o src/sam_encode.o: PGO_CXXFLAGS =
endif

# (The DISABLE_BATCHED_MATESW control flag was removed with the scalar
# mate-rescue path: mate rescue is always the batched SIMD kernel now.)

# $(STANDALONE_TESTS) is deliberately NOT listed here: those names are real
# linked executables with real prerequisites, and GNU Make treats a .PHONY file
# target as permanently out of date, so listing them relinked all nine on every
# invocation. Their own rules (and the generated .d header deps this Makefile
# now emits) already decide when a relink is needed.
.PHONY:all myall arm64 clean single all-single print-mimalloc-config test test-injection test-mpi FORCE pgo-generate pgo-merge pgo-use pgo-check pgo-clean profile-build profile-clean lto-build lto-clean docs docs-serve docs-cli docs-rescue-knobs docs-clean docs-install-tools
.SUFFIXES:.cpp .c .o

.cpp.o:
	$(CXX) -c $(CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(PGO_ID_CXXFLAGS) $(LTO_CFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# The C TUs in $(OBJS) (src/fast_reader*.c, src/fr_fastq.c). Declared as a
# suffix rule rather than three explicit recipes so a newly added src/*.c cannot
# silently fall through to make's built-in .c.o rule, which carries neither
# $(INCLUDES) (libdeflate, zlib-ng, project headers) nor $(DEPFLAGS).
.c.o:
	$(CC) -c $(CFLAGS) $(LTO_CFLAGS) $(SRC_CFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# The batched suffix sort is the C TU that uses OpenMP. A recipe of its own: a
# target-specific SRC_CFLAGS would also reach the $(FLAGS_STAMP) it depends on.
src/blockbwt.o: src/blockbwt.c
	$(CC) -c $(CFLAGS) $(LTO_CFLAGS) $(SRC_CFLAGS) $(LIBSAIS_OPENMP_CFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Per-tier kernel compile rules. Active only on x86_64 multi-tier builds.
src/%.sse41.o: src/%.cpp
	$(CXX) -c $(BASE_CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(LTO_CFLAGS) $(KERNEL_FLAGS_sse41) $(CPPFLAGS) -DKERNEL_VARIANT=_sse41 $(INCLUDES) $(DEPFLAGS) $< -o $@

src/%.sse42.o: src/%.cpp
	$(CXX) -c $(BASE_CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(LTO_CFLAGS) $(KERNEL_FLAGS_sse42) $(CPPFLAGS) -DKERNEL_VARIANT=_sse42 $(INCLUDES) $(DEPFLAGS) $< -o $@

src/%.avx.o: src/%.cpp
	$(CXX) -c $(BASE_CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(LTO_CFLAGS) $(KERNEL_FLAGS_avx) $(CPPFLAGS) -DKERNEL_VARIANT=_avx $(INCLUDES) $(DEPFLAGS) $< -o $@

src/%.avx2.o: src/%.cpp
	$(CXX) -c $(BASE_CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(LTO_CFLAGS) $(KERNEL_FLAGS_avx2) $(CPPFLAGS) -DKERNEL_VARIANT=_avx2 $(INCLUDES) $(DEPFLAGS) $< -o $@

src/%.avx512bw.o: src/%.cpp
	$(CXX) -c $(BASE_CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(LTO_CFLAGS) $(KERNEL_FLAGS_avx512bw) $(CPPFLAGS) -DKERNEL_VARIANT=_avx512bw $(INCLUDES) $(DEPFLAGS) $< -o $@

# The 64-lane AVX-512BW banded rescue kernel (src/rescue_band_avx512.h): one object in $(OBJS),
# built at the AVX-512BW tier's ISA on x86 whatever the floor, since rescue_band.cpp calls it
# only when the process runs at that tier. On arm64 it compiles to nothing (the generic rule).
ifeq ($(IS_ARM),)
src/rescue_band_avx512.o: src/rescue_band_avx512.cpp
	$(CXX) -c $(BASE_CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(LTO_CFLAGS) $(KERNEL_FLAGS_avx512bw) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@
endif

NATIVE_KERNEL_OBJS = src/kswv.native.o src/bandedSWA.native.o

# Extra compile flags for a test TU that defines its own calloc (today
# test/bns_zero_calloc_test.cpp and test/mem_gen_alt_zero_calloc_test.cpp).
# Such a calloc is malloc + memset, and GCC at -O2 and above folds that pair
# back into a call to calloc -- i.e. into itself, so the test hangs. Disabling
# the malloc builtin stops the fold. Upstream GCC 11 through 15 all do it;
# toolchains that default to _FORTIFY_SOURCE=3 (e.g. Ubuntu 24.04's) dodge it
# only by accident, because memset becomes __memset_chk. Clang does not fold
# inside a function named calloc but accepts the flag. Part of FLAGS_SIG so an
# object built without it is rebuilt. test/regression/calloc_interpose_flag_lint.sh
# fails if a calloc-defining test's recipe does not pass it.
CALLOC_INTERPOSE_CXXFLAGS = -fno-builtin-malloc

# Every object also depends on the compile flags themselves, for two reasons.
#
# Flags that change without any source changing must invalidate the objects
# built with the old ones. An object silently kept across an `arch=` or `ASAN=1`
# switch is the same class of bug the .d files fix, from the other side — and
# this build varies flags mostly from the command line (`arch=`, `ASAN=1`,
# `COVERAGE=1`, `EXTRA_CXXFLAGS=`, `CXX=`), which is why several targets below
# still wipe src/*.o by hand.
#
# It is also what bootstraps the .d files. A worktree built before dependency
# generation existed has objects but no .d, and nothing else in the graph would
# ever recompile them, so the tree would stay unprotected indefinitely. A tree
# with no stamp gets one, which forces exactly one full rebuild.
#
# Keyed on the flag *text*, not on this Makefile's mtime: a comment or target
# edit here (the common case — most Makefile commits touch no flag) must not
# cost a full rebuild, while a command-line flag change must. Same
# write-only-if-changed trick as src/version.h below.
#
# The signature expands in the stamp's context, and GNU make passes a target's
# target-specific variables down to its prerequisites. So when an object with
# a target-specific CXXFLAGS (src/simd_dispatch.o) is the first goal to reach
# the stamp, the stamp records that object's flags and the next build rebuilds
# everything once: an extra rebuild, never a missed one. The PGO flags stay out
# of this: the compile rules add PGO_CXXFLAGS, which no signature field
# expands, and the PGO field records the mode, the profile id, PGO_EXCLUDE and
# pgo-generate / pgo-use's PGO_SUBMAKE_CXXFLAGS (so a plain build after either
# recompiles their objects), so PGO_EXCLUDE's per-object overrides cannot
# change the stamp.
FLAGS_STAMP = .build-flags
FLAGS_SIG = CXX=$(CXX)|CC=$(CC)|CXXFLAGS=$(CXXFLAGS)|BASE_CXXFLAGS=$(BASE_CXXFLAGS)|CFLAGS=$(CFLAGS)|SRC_CFLAGS=$(SRC_CFLAGS)|CPPFLAGS=$(CPPFLAGS)|INCLUDES=$(INCLUDES)|LIBSAIS_CFLAGS=$(LIBSAIS_CFLAGS)|LTO_CFLAGS=$(LTO_CFLAGS)|PGO=$(BWA_PGO_MODE):$(BWA_PGO_ID):$(PGO_EXCLUDE):$(PGO_SUBMAKE_CXXFLAGS)|CALLOC_INTERPOSE_CXXFLAGS=$(CALLOC_INTERPOSE_CXXFLAGS)|TIERS=$(KERNEL_FLAGS_sse41),$(KERNEL_FLAGS_sse42),$(KERNEL_FLAGS_avx),$(KERNEL_FLAGS_avx2),$(KERNEL_FLAGS_avx512bw)

# Passed through the ENVIRONMENT and expanded double-quoted in the recipe, not
# interpolated by make into single quotes. `printf '%s\n' '$(FLAGS_SIG)'` puts the
# flag text inside shell single quotes, so a flag that itself contains a `'` ends
# that quote early. Both outcomes are bad, and the quiet one is worse:
#
#   EXTRA_CXXFLAGS=-DTAG='x'    the quotes are stripped, so the stamp records
#                               -DTAG=x -- IDENTICAL to the stamp for a real
#                               -DTAG=x build. Two different flag sets collide on
#                               one stamp and switching between them rebuilds
#                               nothing, which is exactly the drift this stamp
#                               exists to catch.
#   EXTRA_CXXFLAGS=-DTAG=it's   an odd number of quotes leaves the string
#                               unterminated: `make: *** [.build-flags] Error 127`.
#
# With `export` + "$$FLAGS_SIG" the value never passes through shell quoting, so
# any flag text round-trips verbatim.
export FLAGS_SIG

# The $@.tmp scratch file is shared by concurrent makes in the same tree, the
# same way src/version.h's recipe below is; fix both together if that ever bites.
$(FLAGS_STAMP): FORCE
	@printf '%s\n' "$$FLAGS_SIG" > $@.tmp
	@if ! cmp -s $@.tmp $@ 2>/dev/null; then mv $@.tmp $@; else rm -f $@.tmp; fi

src/main.o $(OBJS) $(KERNEL_TIER_OBJS) $(NATIVE_KERNEL_OBJS) $(STANDALONE_TEST_OBJS) $(LIBSAIS_OBJS): $(FLAGS_STAMP)

# ---- The MPI flavour: bwa-mem3.mpi -----------------------------------------
# A second executable, built from the same objects as bwa-mem3 plus two of its
# own: src/main.mpi.o (src/main.cpp compiled with -DUSE_MPI) and src/mpi_mem.o
# (the MPI driver, the only code that includes <mpi.h>). It aligns one run's
# batches on several MPI ranks and writes what bwa-mem3 writes
# (docs/src/user-guide/mpi.md). bwa-mem3 itself never links MPI.
#
#   USE_MPI unset   build bwa-mem3.mpi too when an MPI compiler wrapper
#                   ($(MPICC), default mpicc) is found and its flags build an
#                   MPI program; skip it otherwise (with a note when the
#                   flags do not work)
#   USE_MPI=1       build it, and fail when no MPI is found
#   USE_MPI=0       never build it
#
# The flags come from MPI_CPPFLAGS and MPI_LIBS when either is set, else from
# the wrapper (scripts/mpi_flags.sh: Open MPI's --showme, MPICH's -compile_info
# / -link_info, or pkg-config). Only flags are taken from the wrapper: the MPI
# objects are compiled and linked with this tree's $(CXX) and flags, so the
# two executables differ only in those two objects. The MPI flags are kept out
# of FLAGS_SIG and get a stamp of their own, so building one flavour after the
# other recompiles only the two MPI objects.
MPI_EXE     := bwa-mem3.mpi
MPICC       ?= mpicc
MPI_FLAGS_STAMP = .build-flags-mpi
MPI_OBJS    = src/main.mpi.o src/mpi_mem.o
ifneq ($(USE_MPI),0)
ifeq ($(ENFORCE_COMPILER_FLOOR),1)
ifeq ($(strip $(MPI_CPPFLAGS)$(MPI_LIBS)),)
    MPI_CPPFLAGS := $(shell sh scripts/mpi_flags.sh compile '$(MPICC)' 2>/dev/null)
    MPI_LIBS     := $(shell sh scripts/mpi_flags.sh link '$(MPICC)' 2>/dev/null)
endif
endif
endif
MPI_FOUND := $(if $(strip $(MPI_LIBS)),1)
# The flags are a C wrapper's, so they link only the C library (-lmpi). An MPI
# built with its deprecated C++ bindings (Debian's Open MPI, for one) pulls them
# in from <mpi.h> when it is compiled as C++, and the link then fails on their
# symbols; these keep <mpi.h> to the C API, which is all mpi_mem.cpp uses.
MPI_SKIP_CXX := -DOMPI_SKIP_MPICXX=1 -DMPICH_SKIP_MPICXX=1
# Unset USE_MPI only builds bwa-mem3.mpi when those flags work: a test program
# that calls MPI_Init must compile and link with $(CXX), with the compile and
# link flags the MPI target uses (a library search path in LDFLAGS, say). A
# stale or broken MPI on PATH is then skipped with a note on stderr (stdout
# carries make's queries, print-CXX among them) instead of failing the default
# build; USE_MPI=1 skips the probe, so a broken MPI fails there with the real
# error.
ifeq ($(USE_MPI),)
ifeq ($(MPI_FOUND),1)
ifeq ($(ENFORCE_COMPILER_FLOOR),1)
    MPI_PROBE := $(shell printf '\043include <mpi.h>\nint main(int c, char **v) { MPI_Init(&c, &v); return MPI_Finalize(); }\n' | $(CXX) -x c++ $(CXXFLAGS) $(CPPFLAGS) $(MPI_SKIP_CXX) $(MPI_CPPFLAGS) - -o /dev/null -x none $(LDFLAGS) $(MPI_LIBS) > /dev/null 2>&1 && echo ok)
    ifneq ($(MPI_PROBE),ok)
        $(warning NOTE: not building $(MPI_EXE): '$(MPICC)' gives MPI flags that $(CXX) cannot build an MPI program with; make USE_MPI=1 shows the error, USE_MPI=0 skips this check.)
        MPI_FOUND :=
    endif
endif
endif
endif
ifeq ($(USE_MPI),1)
ifeq ($(ENFORCE_COMPILER_FLOOR),1)
ifneq ($(MPI_FOUND),1)
    $(error USE_MPI=1, but no MPI was found: '$(MPICC)' is not an MPI compiler wrapper this build can ask for flags (Open MPI or MPICH). Install one, set MPICC=<path to mpicc>, or set MPI_CPPFLAGS and MPI_LIBS)
endif
endif
endif
# What `all` (and the x86 single-binary build) builds besides bwa-mem3: the
# MPI flavour unless USE_MPI=0, when MPI was found. The PGO, profiling and LTO
# builds pass USE_MPI=0, as bwa-mem3.mpi has a fixed name their EXE does not
# change, so their flags would land in the ordinary bwa-mem3.mpi.
MPI_ALL := $(if $(filter 0,$(USE_MPI)),,$(if $(MPI_FOUND),$(MPI_EXE)))
export MPI_FLAGS_SIG := MPI_CPPFLAGS=$(MPI_SKIP_CXX) $(MPI_CPPFLAGS)|MPI_LIBS=$(MPI_LIBS)

$(MPI_FLAGS_STAMP): FORCE
	@printf '%s\n' "$$MPI_FLAGS_SIG" > $@.tmp
	@if ! cmp -s $@.tmp $@ 2>/dev/null; then mv $@.tmp $@; else rm -f $@.tmp; fi

# What bwa-mem3.mpi links besides its prerequisites' contents: the per-tier
# kernel objects the x86 single-binary build adds. When that list changes (a
# `make single` after a baseline build, or back) every object can already
# exist, so the executable relinks on this stamp.
MPI_LINK_STAMP = .build-link-mpi
export MPI_LINK_SIG = KERNEL_TIER_OBJS_LINK=$(KERNEL_TIER_OBJS_LINK)

$(MPI_LINK_STAMP): FORCE
	@printf '%s\n' "$$MPI_LINK_SIG" > $@.tmp
	@if ! cmp -s $@.tmp $@ 2>/dev/null; then mv $@.tmp $@; else rm -f $@.tmp; fi

all:$(EXE) $(MPI_ALL)

# Note: simd_dispatch.cpp is compiled at the regular BASELINE_ARCH like
# every other non-kernel TU. An earlier draft of this PR compiled it at
# -march=x86-64 to keep the precheck path SIGILL-safe on too-old hosts,
# but that broke `g_build_tier` (a `static constexpr` in this TU derived
# from __AVX2__/__SSE4_1__/etc., which only get defined when the matching
# -m flag is in scope). With the override, every binary reported its
# floor as "scalar" and the precheck silently became a no-op.
#
# In practice the precheck path is scalar-only — std::call_once,
# integer comparisons, getenv, snprintf, fputs, exit — with no array
# loops the compiler could autovectorize. main.cpp's preamble before
# the precheck (argc check, rdtsc, sleep, argv strcmp scan) is the
# same shape: scalar branching + libc calls. Even at -mavx2 the
# compiler doesn't emit AVX2 for any of this, so the precheck actually
# fires on EVERY host below the build floor — sse42, sse41, scalar,
# cross-family — not just one tier below. Verified empirically with
# the BWAMEM3_TESTING_HOST_TIER injection test.
#
# The scalar extensions (X86_SCALAR_EXT_FLAGS) are the exception: plain scalar
# code does get them (andn for x & ~y, shlx for a variable shift, movbe for a
# byte swap, popcnt), and the precheck is what tests the host for them. So this
# TU drops all five again (the negation is derived from the list, so the two
# cannot drift); the vector ISA, and with it g_build_tier, stays.
ifeq ($(IS_ARM),)
src/simd_dispatch.o: CXXFLAGS += $(patsubst -m%,-mno-%,$(X86_SCALAR_EXT_FLAGS))
endif

# Regenerate src/version.h on every invocation, but only touch the file
# (and thus trigger a main.o rebuild) when the string actually changed.
# Must be declared after `all:$(EXE)` so FORCE is never picked as the
# default goal when the caller supplies `arch=...` (which skips the
# `myall:` dispatch branch).
FORCE:
src/version.h: FORCE
	@printf '#ifndef BWA_MEM3_VERSION_H\n#define BWA_MEM3_VERSION_H\n#define PACKAGE_VERSION "%s"\n#endif\n' '$(VERSION_STRING)' > $@.tmp
	@if ! cmp -s $@.tmp $@ 2>/dev/null; then mv $@.tmp $@; else rm -f $@.tmp; fi

src/main.o: src/version.h
src/fastmap.o: src/version.h
src/pestat.o: src/version.h

# Baseline ISA tier for non-kernel TUs in the x86 single-binary build.
# avx2 is the minimum (and default): every host that runs bwa-mem3 in
# practice has AVX2 (Haswell, 2013+; any host with AVX-512 also has AVX2),
# and the batched mate-rescue kernels require AVX2+ (the pre-AVX2 scalar
# fallback was removed), so a sub-AVX2 baseline is refused at configure
# time (see the arch= guard above). Override to avx512bw to raise the
# baseline; the per-tier kernel objects are still compiled at every tier
# regardless, so kernel dispatch across avx2/avx512bw hosts continues to
# work.
BASELINE_ARCH ?= avx2

# Single-binary multi-tier build. All kernel TUs are compiled at every
# tier; the dispatcher picks the right per-tier subclass at runtime.
# Replaces the `multi` target's 5 sequential clean rebuilds + execv launcher.
.PHONY: single
single: $(if $(filter 1,$(USE_MIMALLOC)),$(MIMALLOC_LIB)) $(if $(filter 1,$(ZLIBNG_USE_VENDORED)),$(ZLIBNG_LIB))
ifneq ($(IS_ARM),)
	@echo "ARM64 detected - building single arm64 binary instead of multi-tier"
	$(MAKE) arm64
else
	$(MAKE) arch=$(BASELINE_ARCH) EXE=bwa-mem3 CXX="$(CXX)" KERNEL_TIER_OBJS_LINK="$(KERNEL_TIER_OBJS)" all-single
endif

# Internal: builds the single binary with the BASELINE_ARCH tier for
# non-kernel TUs and links all KERNEL_TIER_OBJS_LINK on top.
.PHONY: all-single
all-single: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) $(if $(filter 1,$(USE_MIMALLOC)),$(MIMALLOC_LIB)) $(if $(filter 1,$(ZLIBNG_USE_VENDORED)),$(ZLIBNG_LIB)) $(KERNEL_TIER_OBJS_LINK) src/main.o $(MPI_ALL)
	$(CXX) $(CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) $(LTO_LDFLAGS) src/main.o $(KERNEL_TIER_OBJS_LINK) $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) $(MIMALLOC_LDFLAGS) -o $(EXE)

# ARM64/Apple Silicon build target - single binary, no multi-binary launcher needed
arm64:
	rm -f src/*.o $(BWA_LIB)
	$(MAKE) arch=arm64 EXE=bwa-mem3.arm64 CXX="$(CXX)" all
	ln -sf bwa-mem3.arm64 bwa-mem3


$(EXE):$(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) $(if $(filter 1,$(USE_MIMALLOC)),$(MIMALLOC_LIB)) $(if $(filter 1,$(ZLIBNG_USE_VENDORED)),$(ZLIBNG_LIB)) src/main.o
	$(CXX) $(CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) $(LTO_LDFLAGS) src/main.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) $(MIMALLOC_LDFLAGS) -o $@

# The MPI flavour (see "The MPI flavour" above): linked as bwa-mem3 is (with
# the x86 single-binary build's per-tier kernels when that build asks for it),
# with the two MPI objects in place of src/main.o and the MPI library last.
$(MPI_EXE): $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) $(if $(filter 1,$(USE_MIMALLOC)),$(MIMALLOC_LIB)) $(if $(filter 1,$(ZLIBNG_USE_VENDORED)),$(ZLIBNG_LIB)) $(KERNEL_TIER_OBJS_LINK) $(MPI_OBJS) $(MPI_LINK_STAMP)
	$(CXX) $(CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) $(LTO_LDFLAGS) $(MPI_OBJS) $(KERNEL_TIER_OBJS_LINK) $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) $(MIMALLOC_LDFLAGS) $(MPI_LIBS) -o $@

$(MPI_OBJS): $(FLAGS_STAMP) $(MPI_FLAGS_STAMP) src/version.h
MPI_REQUIRE = @if [ -z '$(strip $(MPI_LIBS))' ]; then echo "error: building $@ needs MPI: install Open MPI or MPICH, set MPICC=<path to mpicc>, or set MPI_CPPFLAGS and MPI_LIBS" >&2; exit 1; fi

src/main.mpi.o: src/main.cpp
	$(MPI_REQUIRE)
	$(CXX) -c $(CXXFLAGS) $(PGO_CXXFLAGS) $(PGO_SUBMAKE_CXXFLAGS) $(PGO_ID_CXXFLAGS) $(LTO_CFLAGS) $(CPPFLAGS) -DUSE_MPI $(MPI_SKIP_CXX) $(INCLUDES) $(MPI_CPPFLAGS) $(DEPFLAGS) $< -o $@

# No profile covers the MPI driver, so it is compiled without one.
src/mpi_mem.o: src/mpi_mem.cpp
	$(MPI_REQUIRE)
	$(CXX) -c $(CXXFLAGS) $(LTO_CFLAGS) $(CPPFLAGS) -DUSE_MPI $(MPI_SKIP_CXX) $(INCLUDES) $(MPI_CPPFLAGS) $(DEPFLAGS) $< -o $@

# Regression test for issue 38 / upstream PR 289: exercises an all-len1==0
# batch that drives each SIMD kswv kernel through the nrow==0 path. Without
# the post-loop `if (i > 0)` guard, the rowMax store writes SIMD_WIDTH* bytes
# before the allocation and aborts at a later allocator operation; under
# asan the write is reported directly.
#
# On x86 multi-tier builds, libbwa.a's baseline kswv.o is compiled at the
# BASELINE_ARCH tier (avx2 by default, avx512bw if overridden), so on a
# host above the baseline it would not exercise the host's widest kswv.
# Compile a separate native-tier copy of kswv.cpp (src/kswv.native.o) and
# link it ahead of libbwa.a so the linker picks the host's native-ISA
# concrete kswv class regardless of BASELINE_ARCH. On arm64 -march=native
# resolves to the NEON path already covered by the baseline objects.
src/kswv.native.o: src/kswv.cpp
	$(CXX) -c $(BASE_CXXFLAGS) -march=native $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

kswv_nrow_zero_test: $(BWA_LIB) $(HTS_LIB) src/kswv.native.o test/kswv_nrow_zero_test.o
	$(CXX) $(BASE_CXXFLAGS) -march=native $(LDFLAGS) test/kswv_nrow_zero_test.o src/kswv.native.o $(BWA_LIB) $(LIBS) -o $@

# Issue 173 / Task 2: mat-aware make_kswv freed-cell detection. Mirrors the
# kswv_nrow_zero_test link line (native-tier kswv ahead of libbwa.a so the
# host's concrete kswv class is linked) plus the doctest include path.
kswv_freed_cell_test: $(BWA_LIB) $(HTS_LIB) src/kswv.native.o test/kswv_freed_cell_test.o
	$(CXX) $(BASE_CXXFLAGS) -march=native $(LDFLAGS) test/kswv_freed_cell_test.o src/kswv.native.o $(BWA_LIB) $(LIBS) -o $@

# Native-tier copy of bandedSWA.cpp, linked ahead of libbwa.a for the same
# reason as src/kswv.native.o: on x86 multi-tier builds libbwa.a's baseline
# bandedSWA.o is compiled at BASELINE_ARCH (avx2), which lacks the 512-wide
# wrappers; the native copy guarantees the host's widest getScores8/16 (and
# their PFD8/PFD16 prefetch sites) are the ones these tests exercise.
# On arm64 -march=native resolves to the NEON baseline already.
src/bandedSWA.native.o: src/bandedSWA.cpp
	$(CXX) -c $(BASE_CXXFLAGS) -march=native $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Test-only second copy of bandedSWA.cpp (aarch64 only), linked into the unit
# binary next to libbwa.a's copy: BSW8_ROW_LEAN and BSW8_SKEW flipped, symbols
# renamed with a _rowalt suffix. See BSW8_ROW_LEAN in src/bandedSWA.cpp. Built
# here with the libbwa.a object's compile line plus the two -D flags, minus
# $(LTO_CFLAGS) and the PGO flags: it is linked only into test binaries, whose
# links are not LTO links (test/Makefile's standalone path is the exception,
# noted there). Never linked into bwa-mem3.
ifneq ($(IS_ARM),)
ROWALT_KERNEL_OBJ := src/bandedSWA.rowalt.o
$(ROWALT_KERNEL_OBJ): src/bandedSWA.cpp $(FLAGS_STAMP)
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) -DKERNEL_VARIANT=_rowalt -DBSW8_ROW_LEAN_INVERT=1 $(INCLUDES) $(DEPFLAGS) $< -o $@
endif

# getScores8/16 padding-lane / prefetch contract regression. Meaningful under
# ASan (`make ASAN=1 bandedswa_padding_test`): a tight-allocation caller that
# over-reads the SeqPair array aborts; the bounded prefetch runs clean.
bandedswa_padding_test: $(BWA_LIB) $(HTS_LIB) src/bandedSWA.native.o test/bandedswa_padding_test.o
	$(CXX) $(BASE_CXXFLAGS) -march=native $(LDFLAGS) test/bandedswa_padding_test.o src/bandedSWA.native.o $(BWA_LIB) $(LIBS) -o $@

# Uninitialized-padded-lane gate for the banded-SW kernels
# (BandedPairWiseSW::getScores8/16). Meaningful under MemorySanitizer
# (`make MSAN=1 kernel_padded_lane_uninit_test`) or Valgrind memcheck: it hands
# the kernels a RAW-malloc'd (never value-initialized) pair array so the padding
# lanes are genuinely uninitialized, and any tier that reads a padded-lane field
# it did not first write is reported as a use of an uninitialized value. Links
# the native-tier bandedSWA object so the host's widest getScores8/16 wrappers
# are the ones exercised. (The kswv counterpart is a follow-up -- see the test's
# header comment -- so this recipe links bandedSWA only.)
kernel_padded_lane_uninit_test: $(BWA_LIB) $(HTS_LIB) src/bandedSWA.native.o test/kernel_padded_lane_uninit_test.o
	$(CXX) $(BASE_CXXFLAGS) -march=native $(LDFLAGS) test/kernel_padded_lane_uninit_test.o src/bandedSWA.native.o $(BWA_LIB) $(LIBS) -o $@

# Unsigned h0-prefix seed regression: getScores8 vs scalar at zdrop > 126 with
# seed prefix bytes > 127 (the range the old signed seed could not represent).
bandedswa_highzdrop_seed_test: $(BWA_LIB) $(HTS_LIB) src/bandedSWA.native.o test/bandedswa_highzdrop_seed_test.o
	$(CXX) $(BASE_CXXFLAGS) -march=native $(LDFLAGS) test/bandedswa_highzdrop_seed_test.o src/bandedSWA.native.o $(BWA_LIB) $(LIBS) -o $@

# Negative-h0 regression: an 8-bit lane whose seed score is negative (--meth
# rescores seeds in original space) must score the same alone as in any group.
bandedswa_negative_h0_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) src/bandedSWA.native.o test/bandedswa_negative_h0_test.o
	$(CXX) $(BASE_CXXFLAGS) -march=native $(LDFLAGS) test/bandedswa_negative_h0_test.o src/bandedSWA.native.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

# High-h0 / small-zdrop z-drop regression: getScores8 vs scalar with the seed
# score h0 above zdrop+1 at small zdrop (the region a relaxed 8-bit routing
# envelope would newly admit), where the z-drop drift's unset-best sentinel used
# to fire the z-drop one row early.
bandedswa_high_h0_zdrop_test: $(BWA_LIB) $(HTS_LIB) src/bandedSWA.native.o test/bandedswa_high_h0_zdrop_test.o
	$(CXX) $(BASE_CXXFLAGS) -march=native $(LDFLAGS) test/bandedswa_high_h0_zdrop_test.o src/bandedSWA.native.o $(BWA_LIB) $(LIBS) -o $@

# Build the test binaries with the same ARCH_FLAGS as libbwa.a so the
# test binary's kswv.h preprocessor state (SIMD_WIDTH8, BWA_TESTS_HAVE_KSWV)
# matches what libbwa.a was compiled with. Consumed by ci.yml so that e.g.
# the sse41 matrix row builds test/framework with -msse4.1 only (matching
# libbwa.a, which then lacks kswv::getScores8 — the BWA_TESTS_HAVE_KSWV
# macro guards the test away).
.PHONY: test-binaries
# $(HTS_LIB) is a real link-time dep: test/Makefile's bwa_mem3_tests_unit
# recipe references ../ext/htslib/libhts.a directly. Without this prereq,
# callers that skip the bwa-mem3 binary build (which builds it as a
# side-effect of $(EXE) deps) link-fail.
test-binaries: $(BWA_LIB) $(HTS_LIB) $(ROWALT_KERNEL_OBJ)
	$(MAKE) -C test framework unit integration tools \
	    CXX="$(CXX)" \
	    COVERAGE=$(COVERAGE) \
	    COVERAGE_OPT='$(COVERAGE_OPT)' \
	    ASAN=$(ASAN) \
	    ARCH_FLAGS_FROM_PARENT='$(ARCH_FLAGS)' \
	    ARM_CPU='$(ARM_CPU)' \
	    ARM_TUNE='$(ARM_TUNE)' \
	    ARM_CACHE_LINE='$(or $(ARM_CACHE_LINE),128)' \
	    HTSLIB_static_LIBS='$(HTSLIB_static_LIBS)' \
	    HTSLIB_static_LDFLAGS='$(HTSLIB_static_LDFLAGS)'

shm_section_find_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/shm_section_find_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/shm_section_find_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

detect_sa_compx_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/detect_sa_compx_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/detect_sa_compx_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

shm_pack_round_trip_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/shm_pack_round_trip_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/shm_pack_round_trip_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

shm_lock_destroy_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/shm_lock_destroy_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/shm_lock_destroy_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

shm_stage_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/shm_stage_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/shm_stage_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

shm_seed_jump_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/shm_seed_jump_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/shm_seed_jump_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

shm_span_alloc_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/shm_span_alloc_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/shm_span_alloc_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

shm_fallback_layout_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/shm_fallback_layout_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/shm_fallback_layout_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

shm_thp_advise_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/shm_thp_advise_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/shm_thp_advise_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

index_load_timing_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/index_load_timing_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/index_load_timing_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

kt_for_pool_test: $(BWA_LIB) $(HTS_LIB) test/kt_for_pool_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/kt_for_pool_test.o $(BWA_LIB) $(LIBS) -o $@

# mem_chain2aln_across_reads_V2 srtgg growth-loop regression. Meaningful under
# ASan (`make ASAN=1 srtgg_grow_multi_test`): a single chain with a seed count
# past a single doubling of srtgg's initial capacity over-writes the buffer
# under the buggy single-doubling growth; the loop-until-it-fits fix runs
# clean. See the test's header comment.
srtgg_grow_multi_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/srtgg_grow_multi_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/srtgg_grow_multi_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

# kopen_pipe_status_test links libbwa.a for kopen/kclose (src/kopen.o) and
# exercises the `<cmd` pipe path with synthetic producers; no fixture, no arch.
kopen_pipe_status_test: $(BWA_LIB) $(HTS_LIB) test/kopen_pipe_status_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/kopen_pipe_status_test.o $(BWA_LIB) $(LIBS) -o $@

# cli_arg_safety_test links libbwa.a for bwa_insert_header/bwa_escape and
# bseq_classify; exercises -R/-H escape and the -p empty-batch path. No arch.
cli_arg_safety_test: $(BWA_LIB) $(HTS_LIB) test/cli_arg_safety_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/cli_arg_safety_test.o $(BWA_LIB) $(LIBS) -o $@

# Includes bwa.cpp with TU-local allocation hooks; its production-source coverage
# merges with libbwa.a's counters without interposing on other tests.
# The test defines every bwa.cpp symbol itself (via #include), so it links only
# because the archive member bwa.o is never pulled from libbwa.a.
sidecar_oom_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/sidecar_oom_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/sidecar_oom_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

test/sidecar_oom_test.o: test/sidecar_oom_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# pwrite_all_status_test: header-only io_utils.h contract; links libbwa for err_fatal.
pwrite_all_status_test: $(BWA_LIB) $(HTS_LIB) test/pwrite_all_status_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/pwrite_all_status_test.o $(BWA_LIB) $(LIBS) -o $@

# Standalone on purpose: it defines its own calloc so a zero-size request can
# return NULL, and that interposition must not reach any other test. See the
# header comment in the source.
bns_zero_calloc_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/bns_zero_calloc_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/bns_zero_calloc_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

# Interpose calloc to catch allocation attempts before meth metadata validation.
meth_restore_order_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/meth_restore_order_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/meth_restore_order_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

test/meth_restore_order_test.o: test/meth_restore_order_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CALLOC_INTERPOSE_CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Compile+link smoke test for the fmi_seed_api.h facade: proves the header's
# extern "C" section and every declared symbol actually resolve against
# libbwa.a, standing in for the external (e.g. minibwa) consumer build. Not
# part of $(STANDALONE_TESTS)/`test:` -- it is a link-surface check, not a
# behavioral regression test.
.PHONY: smoke
smoke: fmi_seed_api_smoke
	./fmi_seed_api_smoke

fmi_seed_api_smoke: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) $(if $(filter 1,$(USE_MIMALLOC)),$(MIMALLOC_LIB)) test/fmi_seed_api_smoke.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/fmi_seed_api_smoke.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) $(MIMALLOC_LDFLAGS) -o $@

test/fmi_seed_api_smoke.o: test/fmi_seed_api_smoke.cpp $(FLAGS_STAMP)
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Exactness + timing harness for the banded mate rescue (src/rescue_band.{h,cpp});
# its header lists the modes. CI runs a bounded `eq` on generated jobs on every
# row, at the row's own arch=; longer runs and real-data dumps are manual. The
# banded kernel is NEON on aarch64 and AVX2 on x86, so on x86 build it with
# arch=avx2 or arch=avx512bw: the default x86 flags stop at SSE4.1, where there
# is no kernel, rescue_band_enabled() is false and the harness fails rather than
# compare kswv with itself.
.PHONY: rescue-band-harness
rescue-band-harness: rescue_band_harness

# The SIMD rescue-pruning filter (NEON on aarch64, the SSE4.1 / SSSE3 port on x86) vs the scalar
# filter: decisions, the view band planning reads, the component list and the repeat memo
# (test/rescue_prune_eq.cpp). Header-only. CI runs a bounded `fuzz` on every row, at the row's own
# arch= (and on x86 also an AVX-512BW build, where the runner has it); real-data dumps are manual.
# On x86 build it with arch=avx2 or arch=avx512bw: the default x86 flags stop at SSE4.1, where no
# SIMD filter is compiled in and the test's #error stops the build.
.PHONY: rescue-prune-eq
rescue-prune-eq: rescue_prune_eq

# Compiled and linked in one step, so the dependency file is named explicitly: it lands in
# test/, where the `-include test/*.d` below and `clean` already find it, and lists every
# header the harness reads. The hand list stays as the bootstrap for a tree with no .d yet.
rescue_prune_eq: test/rescue_prune_eq.cpp src/rescue_prune.h src/rescue_prune_neon.h src/rescue_prune_x86.h src/x86_soa_pack.h src/neon_transpose.h src/kswv_quantum.h $(FLAGS_STAMP)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(DEPFLAGS) -MF test/rescue_prune_eq.d -MT $@ $< -o $@

# libbwa.a carries the per-tier kswv objects make_kswv dispatches to, so the harness's kswv
# reference runs at the host's tier (or BWAMEM3_FORCE_TIER's).
rescue_band_harness: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) $(if $(filter 1,$(USE_MIMALLOC)),$(MIMALLOC_LIB)) test/rescue_band_harness.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/rescue_band_harness.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) $(MIMALLOC_LDFLAGS) -o $@

test/rescue_band_harness.o: test/rescue_band_harness.cpp $(FLAGS_STAMP)
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Kernel-level differential of the banded rescue kernels (rb_dp_wave2 vs rb_dp_core<true>, every
# row maximum, gmax, te and query end): the NEON kernels on aarch64 and the AVX2 kernels on x86
# with an avx2 or avx512bw floor. It #includes src/rescue_band.cpp to reach the static kernels;
# libbwa.a supplies everything else. It builds to a SKIP only on an x86 floor without the AVX2
# band kernel.
.PHONY: rescue-band-kernel-eq
rescue-band-kernel-eq: rescue_band_kernel_eq
rescue_band_kernel_eq: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) $(if $(filter 1,$(USE_MIMALLOC)),$(MIMALLOC_LIB)) test/rescue_band_kernel_eq.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/rescue_band_kernel_eq.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) $(MIMALLOC_LDFLAGS) -o $@

test/rescue_band_kernel_eq.o: test/rescue_band_kernel_eq.cpp src/rescue_band.cpp $(FLAGS_STAMP)
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Regression test for the fmi_seed_api.h facade's max_occ guard: forwarding
# max_occ <= 0 into FMI_search::get_sa_entries_prefetch divides by max_occ.
# Requires a real index prefix argument (see test/run_unit_tests.sh), unlike
# the link-surface-only fmi_seed_api_smoke target above.
fmi_seed_api_guards_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) $(if $(filter 1,$(USE_MIMALLOC)),$(MIMALLOC_LIB)) test/fmi_seed_api_guards_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/fmi_seed_api_guards_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) $(MIMALLOC_LDFLAGS) -o $@

test/fmi_seed_api_guards_test.o: test/fmi_seed_api_guards_test.cpp $(FLAGS_STAMP)
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Unit test for the nst_nt4_decode helper (nt4 re-encoding, signed-char safety).
nst_nt4_decode_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/nst_nt4_decode_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/nst_nt4_decode_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@
test/nst_nt4_decode_test.o: test/nst_nt4_decode_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Alloc-guard regression tests: memory-safety guard paths that do not fire on
# valid input (see each source header for what old-vs-new behavior it pins).
read_arena_overflow_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/read_arena_overflow_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/read_arena_overflow_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@
test/read_arena_overflow_test.o: test/read_arena_overflow_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

packed_text_neg_nbases_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/packed_text_neg_nbases_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/packed_text_neg_nbases_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@
test/packed_text_neg_nbases_test.o: test/packed_text_neg_nbases_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

packed_text_overflow_nbases_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/packed_text_overflow_nbases_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/packed_text_overflow_nbases_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@
test/packed_text_overflow_nbases_test.o: test/packed_text_overflow_nbases_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

mem_gen_alt_zero_calloc_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/mem_gen_alt_zero_calloc_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/mem_gen_alt_zero_calloc_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@
test/mem_gen_alt_zero_calloc_test.o: test/mem_gen_alt_zero_calloc_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CALLOC_INTERPOSE_CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# err_fgets must name EOF as EOF, not a stale strerror. Links libbwa for
# err_fgets / _err_fatal_simple; forked child captures the abort diagnostic.
err_fgets_eof_test: $(BWA_LIB) $(HTS_LIB) $(LIBSAIS_OBJS) test/err_fgets_eof_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/err_fgets_eof_test.o $(BWA_LIB) $(LIBSAIS_OBJS) $(LIBS) -o $@

# fast_reader is C (not C++); the implicit .c rule omits $(INCLUDES), so give
# these objects explicit rules carrying the project include paths (incl.
# libdeflate) and preprocessor defines.
# fast_reader.c #includes <zlib-ng.h>, which pulls the CMake-generated
# zconf-ng.h / zlib_name_mangling-ng.h from the vendored build dir, so the
# vendored archive (which generates those headers as a side effect) must be
# built first. Gated on ZLIBNG_USE_VENDORED so the host-package fallback build
# doesn't try to build the submodule.
# The header prerequisites these three rules used to list by hand are now
# generated (see $(DEPFLAGS)); the hand lists were already incomplete —
# fast_reader.c includes stage_prof.h and fast_reader_bseq.c includes utils.h
# and stage_prof.h, none of which were listed. Only the extra non-header
# prerequisite remains: fast_reader.c needs the vendored zlib-ng archive built
# first for its CMake-generated headers.
src/fast_reader.o: src/fast_reader.c $(if $(filter 1,$(ZLIBNG_USE_VENDORED)),$(ZLIBNG_LIB))
src/fast_reader_bseq.o: src/fast_reader_bseq.c
src/fr_fastq.o: src/fr_fastq.c
# The gzip checkpoint engine also includes the generated native zlib-ng headers.
src/gzip_index.o: src/gzip_index.c $(if $(filter 1,$(ZLIBNG_USE_VENDORED)),$(ZLIBNG_LIB))
src/gzip_index_cli.o: src/gzip_index_cli.c

# Standalone stage_prof helper unit test (stats + clocks + NaN init). Links only
# pthread + libm, so it needs no bwa-mem3/htslib build. Built with -DSTAGE_PROF
# so the real implementation (not the no-op inlines) is exercised.
stage_prof_test: src/stage_prof.cpp src/stage_prof.h test/stage_prof_test.cpp test/framework/temp_dir.h test/framework/temp_path.h
	$(CXX) -O2 -std=gnu++14 -DSTAGE_PROF=1 -Isrc src/stage_prof.cpp test/stage_prof_test.cpp -lpthread -lm -o $@

# Standalone fast_reader correctness self-test (plain/gzip/multi-member/BGZF
# round-trips, and the parallel BGZF decode against the serial one). Links only
# zlib, libdeflate and pthreads, so it needs no bwa-mem3 build.
# Include / link flags shared by the standalone fast_reader test binaries.
# zlib-ng resolution matches the main build: vendored static archive by default
# (ext/zlib-ng build dir for the generated headers, libz-ng.a for the symbols),
# host package as the opt-out fallback.
FAST_READER_TEST_INC = -Isrc
# -pthread: fast_reader.c runs the parallel BGZF decode workers.
FAST_READER_TEST_LIB = -pthread
ifeq ($(ZLIBNG_USE_VENDORED),1)
    FAST_READER_TEST_INC += -I$(ZLIBNG_SRC) -I$(ZLIBNG_BUILD)
    FAST_READER_TEST_ZLIBNG = $(ZLIBNG_LIB)
    FAST_READER_TEST_DEP    = $(ZLIBNG_LIB)
else
    FAST_READER_TEST_ZLIBNG = -lz-ng
endif
# These binaries compile the reader sources directly (no .d files), so the
# headers those sources and the tests include directly are listed by hand as
# prerequisites: a change to one rebuilds them. The headers that bwa.h pulls in
# (bntseq.h, bwt.h, ...) are not listed; a clean build picks those up.
FAST_READER_TEST_HDRS = src/fast_reader.h src/fr_fastq.h src/fast_reader_bseq.h src/read_arena.h \
                        src/stage_prof.h src/utils.h src/bwa.h src/read_pack.h
ifeq ($(UNAME_S),Darwin)
    FAST_READER_TEST_INC += -I$(LIBDEFLATE_PREFIX)/include
    FAST_READER_TEST_LIB += -L$(LIBDEFLATE_PREFIX)/lib
    ifneq ($(ZLIBNG_USE_VENDORED),1)
        FAST_READER_TEST_INC += -I$(ZLIBNG_PREFIX)/include
        FAST_READER_TEST_LIB += -L$(ZLIBNG_PREFIX)/lib
    endif
endif
# Keep the standalone default -O2; coverage flags apply to both compilation and
# linking in this single driver invocation. The stamp rebuilds on mode changes.
fast_reader_selftest: src/fast_reader.c test/fast_reader_selftest.c test/gz_test_util.h test/framework/temp_path.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP) $(FLAGS_STAMP)
	$(CC) -O2 -Wall -Wextra $(if $(COVERAGE),$(COVERAGE_FLAGS)) -DFR_TEST_SCAN_COUNTS $(FAST_READER_TEST_INC) test/fast_reader_selftest.c src/fast_reader.c $(FAST_READER_TEST_LIB) -lz $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@

# Differential test: fr_fastq vs kseq, byte-identical record parsing. Links only
# zlib + zlib-ng + libdeflate (kseq.h is header-only), so it needs no bwa-mem3 build.
# Built with $(SRC_CFLAGS), the flags the aligner's reader TUs get, so it checks
# the parser at the shipped optimization level and ISA flags.
fr_fastq_diff_test: src/fr_fastq.c src/fast_reader.c test/fr_fastq_diff_test.c test/fr_fastq_corpus.h test/reader_link_stubs.h test/framework/temp_path.h src/kseq.h src/kseq_reads.h test/gz_test_util.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP) $(FLAGS_STAMP)
	$(CC) $(CFLAGS) $(SRC_CFLAGS) $(CPPFLAGS) -Wall -Wextra $(FAST_READER_TEST_INC) test/fr_fastq_diff_test.c src/fr_fastq.c src/fast_reader.c $(FAST_READER_TEST_LIB) -lz $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@

# Read+parse microbenchmark: kseq vs fr_fastq on a real FASTQ (no index/align).
# Usage: ./fr_fastq_bench {kseq|frfastq} reads.fq[.gz] [reps]
fr_fastq_bench: src/fr_fastq.c src/fast_reader.c test/fr_fastq_bench.c test/reader_link_stubs.h src/kseq.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP)
	$(CC) -O2 -Wall -Wextra $(FAST_READER_TEST_INC) test/fr_fastq_bench.c src/fr_fastq.c src/fast_reader.c $(FAST_READER_TEST_LIB) -lz $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@

# The three bseq_read_* tests below, fr_fastq_src_test, cohort_border_test,
# read_source_test and bgzf_block_walk_test compile their test and the reader TUs in one step, where $(DEPFLAGS) -MF would keep only the last TU's dependencies.
# Each recipe instead writes test/<target>.d first, with one -MM pass over all
# of its sources (the `-include test/*.d` below picks it up, `clean` removes
# it), so a change to any header they include, directly or not, rebuilds them.
# A binary with no .d (built before this rule) is rebuilt once: BSEQ_TEST_NO_D
# adds FORCE while test/<target>.d is missing. `clean` removes the binaries
# with their .d. A recipe that compiles with more preprocessing flags than
# its -I list passes them as the call's argument, so a header those flags name
# (CPPFLAGS=-include <header>, say) is in the .d too:
# $(call BSEQ_TEST_DEPS,<flags>).
BSEQ_TEST_SRCS = src/fr_fastq.c src/fast_reader.c src/fast_reader_bseq.c src/fatal_exit.c
BSEQ_TEST_DEPS = $(CC) -MM -MP -MT $@ $(1) $(FAST_READER_TEST_INC) test/$@.c $(BSEQ_TEST_SRCS) > test/$@.d
BSEQ_TEST_NO_D = $(if $(wildcard test/$(1).d),,FORCE)

# fr_fastq over a caller-supplied byte source (fr_fastq_init_src) against the
# same parser over a file: records, fr_fastq_tell offsets, FR_SRC_BREAK segments
# served in any order, and bseq_read_fast over sources. Reader TUs only, built
# with the reader's shipped flags like fr_fastq_diff_test, plus
# -DFR_TEST_SCAN_COUNTS for the parser's refill count. Its sources are
# BSEQ_TEST_SRCS, so it writes its test/<target>.d the same way (it includes
# bwa.h, whose own headers the list here does not name).
fr_fastq_src_test: $(BSEQ_TEST_SRCS) $(call BSEQ_TEST_NO_D,fr_fastq_src_test) test/fr_fastq_src_test.c test/fr_fastq_corpus.h test/test_alloc_util.h test/reader_link_stubs.h test/framework/temp_path.h src/kvec.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP) $(FLAGS_STAMP)
	$(call BSEQ_TEST_DEPS,$(CFLAGS) $(SRC_CFLAGS) $(CPPFLAGS) -DFR_TEST_SCAN_COUNTS)
	$(CC) $(CFLAGS) $(SRC_CFLAGS) $(CPPFLAGS) -Wall -Wextra -DFR_TEST_SCAN_COUNTS $(FAST_READER_TEST_INC) test/fr_fastq_src_test.c $(BSEQ_TEST_SRCS) $(FAST_READER_TEST_LIB) -lz $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@

# Regression: bseq_read_fast must not overrun its buffer in paired-end mode when
# the initial capacity estimate is odd (a paired iteration writes two records
# but capacity is checked once). Always built with ASan so the overflowing write
# aborts on regression; links only the reader TUs (no bwa-mem3 build), like
# fr_fastq_diff_test. Built and run per-row by the CI matrix (ci.yml).
bseq_read_pe_oob_test: $(BSEQ_TEST_SRCS) $(call BSEQ_TEST_NO_D,bseq_read_pe_oob_test) test/bseq_read_pe_oob_test.c test/reader_link_stubs.h test/framework/temp_path.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP)
	$(BSEQ_TEST_DEPS)
	$(CC) -O1 -g -fsanitize=address -fno-omit-frame-pointer -Isrc -Wall -Wextra $(FAST_READER_TEST_INC) test/bseq_read_pe_oob_test.c $(BSEQ_TEST_SRCS) $(FAST_READER_TEST_LIB) -lz $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@

# Coverage for bseq_read_fast's copy_comment/-C gate (bseq1_t.comment set only
# when the caller asked AND the record had a comment), across SE/PE. The parser
# is covered by fr_fastq_diff_test; this drives the adapter. Reader TUs only.
bseq_read_comment_copy_test: $(BSEQ_TEST_SRCS) $(call BSEQ_TEST_NO_D,bseq_read_comment_copy_test) test/bseq_read_comment_copy_test.c test/reader_link_stubs.h test/framework/temp_path.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP)
	$(BSEQ_TEST_DEPS)
	$(CC) -O2 -Isrc -Wall -Wextra $(FAST_READER_TEST_INC) test/bseq_read_comment_copy_test.c $(BSEQ_TEST_SRCS) $(FAST_READER_TEST_LIB) -lz $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@

# Regression: bseq_read_fast must fail (exit 1), not swallow a truncated
# gzip member as clean EOF. Drives the full fast_reader -> fr_fastq ->
# bseq_read_fast chain over a mid-member-truncated .fq.gz; the forked child must
# exit 1 with the reader's error rather than reach a clean n==0 EOF. Reader TUs
# only (no bwa-mem3 build), like bseq_read_comment_copy_test. Built and run in
# ci.yml.
bseq_read_truncated_gzip_test: $(BSEQ_TEST_SRCS) $(call BSEQ_TEST_NO_D,bseq_read_truncated_gzip_test) test/bseq_read_truncated_gzip_test.c test/gz_test_util.h test/reader_link_stubs.h test/framework/temp_path.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP)
	$(BSEQ_TEST_DEPS)
	$(CC) -O2 -Isrc -Wall -Wextra $(FAST_READER_TEST_INC) test/bseq_read_truncated_gzip_test.c $(BSEQ_TEST_SRCS) $(FAST_READER_TEST_LIB) -lz $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@
# cohort_border_test -- cohort_scan_next (the batch-border search) against
# bseq_read_fast, batch by batch: read, template and base counts, errors,
# name hashes, byte ranges that parse alone to the batch's reads, and borders
# that pass the parser's segment-start check when served as breaks. Reader TUs
# plus cohort_border.c only (no bwa-mem3 build), like bseq_read_comment_copy_test,
# less src/fatal_exit.c: the test has its own err_fatal_reader, to compare the
# reader's message with the scan's.
# Also run by `make test`: cohort_scan_next copies bseq_read_fast's batch loop,
# and this is the check that an edit to one was made to the other. It writes
# its test/<target>.d like the bseq_read_* tests above (one -MM pass over all
# of its sources, cohort_border.c included), so a header it reaches only
# through bwa.h (kstring.h, say) rebuilds it too.
COHORT_TEST_SRCS := $(filter-out src/fatal_exit.c,$(BSEQ_TEST_SRCS))
cohort_border_test: src/cohort_border.c $(COHORT_TEST_SRCS) $(call BSEQ_TEST_NO_D,cohort_border_test) src/cohort_border.h src/bseq_pairing.h test/cohort_border_test.c test/fr_fastq_corpus.h test/reader_gen_test_util.h test/reader_call_test_util.h test/test_alloc_util.h test/reader_link_stubs.h test/framework/temp_path.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP)
	$(CC) -MM -MP -MT $@ $(FAST_READER_TEST_INC) test/$@.c src/cohort_border.c $(COHORT_TEST_SRCS) > test/$@.d
	$(CC) -O2 -Isrc -Wall -Wextra $(FAST_READER_TEST_INC) test/cohort_border_test.c src/cohort_border.c $(COHORT_TEST_SRCS) $(FAST_READER_TEST_LIB) -lz $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@
# read_source_test -- read_source (a byte source that serves a queue of memory
# and plain-file segments to the FASTQ parser): batches from cohort_scan_next,
# served in any subset and order (batch 0 first and a last batch last, as the
# contract requires) through bseq_read_fast, equal the reader's batches over the
# whole input read for read; plus the source's own contract.
# Reader TUs plus cohort_border.c, read_source.c and gzip_index.c (no aligner, and,
# like cohort_border_test, not src/fatal_exit.c).
# Writes its test/<target>.d like cohort_border_test.
read_source_test: src/read_source.c src/gzip_index.c src/cohort_border.c $(COHORT_TEST_SRCS) $(call BSEQ_TEST_NO_D,read_source_test) src/read_source.h src/gzip_index.h src/cohort_border.h src/bseq_pairing.h test/read_source_test.c test/fr_fastq_corpus.h test/reader_gen_test_util.h test/reader_call_test_util.h test/test_alloc_util.h test/reader_link_stubs.h test/framework/temp_path.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP)
	$(CC) -MM -MP -MT $@ $(FAST_READER_TEST_INC) test/$@.c src/read_source.c src/gzip_index.c src/cohort_border.c $(COHORT_TEST_SRCS) > test/$@.d
	$(CC) -O2 -Isrc -Wall -Wextra $(FAST_READER_TEST_INC) test/read_source_test.c src/read_source.c src/gzip_index.c src/cohort_border.c $(COHORT_TEST_SRCS) $(FAST_READER_TEST_LIB) -lz $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@
# bgzf_block_walk_test -- bgzf_block_walk (the BGZF block map, from headers and
# trailers alone) and read_source's BGZF segments: on generated BGZF files
# (blocks from tiny to 64 KiB, empty blocks, the EOF marker, extra subfields
# before BC, a plain gzip member appended), entering at the walk's answer for
# an offset and reading through read_source gives the bytes of the whole stream
# from that offset; the walk stops at the gzip member; plus the errors.
# Reader TUs plus bgzf_block_walk.c, read_source.c and gzip_index.c (no aligner).
# The test includes bgzf_block_walk.c to count its allocation requests.
# Writes its test/<target>.d like cohort_border_test.
bgzf_block_walk_test: $(call BSEQ_TEST_NO_D,bgzf_block_walk_test) src/bgzf_block_walk.c src/bgzf_block_walk.h src/read_source.c src/read_source.h src/gzip_index.c src/gzip_index.h src/fr_fastq.c src/fast_reader.c test/bgzf_block_walk_test.c test/reader_link_stubs.h test/framework/temp_path.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP)
	$(CC) -MM -MP -MT $@ $(FAST_READER_TEST_INC) test/$@.c src/read_source.c src/gzip_index.c src/fr_fastq.c src/fast_reader.c > test/$@.d
	$(CC) -O2 -Isrc -Wall -Wextra $(FAST_READER_TEST_INC) test/bgzf_block_walk_test.c src/read_source.c src/gzip_index.c src/fr_fastq.c src/fast_reader.c $(FAST_READER_TEST_LIB) -lz $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@
# Standalone ordinary-gzip checkpoint/sidecar round trips and range extraction
# against the production reader. Native zlib-ng inflate; no aligner or MPI build.
gzip_index_test: src/gzip_index.c src/gzip_index.h src/fast_reader.c test/gzip_index_test.c test/framework/temp_path.h test/gzip_test_util.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP) $(FLAGS_STAMP)
	$(CC) -O2 -DGZIP_INDEX_TESTING=1 -Isrc -Wall -Wextra $(FAST_READER_TEST_INC) test/gzip_index_test.c src/gzip_index.c src/fast_reader.c $(FAST_READER_TEST_LIB) $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@

# Actual gzip-index command entrypoint, with generated input/index extraction.
# Does not exercise main.cpp dispatch or initialize/link MPI.
gzip_index_cli_test: src/gzip_index_cli.c src/gzip_index_cli.h src/gzip_index.c src/gzip_index.h src/fast_reader.c test/gzip_index_cli_test.c test/framework/temp_path.h test/gzip_test_util.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP) $(FLAGS_STAMP)
	$(CC) -O2 -Isrc -Wall -Wextra $(FAST_READER_TEST_INC) test/gzip_index_cli_test.c src/gzip_index_cli.c src/gzip_index.c src/fast_reader.c $(FAST_READER_TEST_LIB) $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@

# Indexed gzip source ranges: member edges, breaks, zero/last ranges,
# expected-byte CRC refusal and checkpoint ownership. No aligner or MPI build.
read_source_gzip_test: src/read_source.c src/read_source.h src/gzip_index.c src/gzip_index.h src/fr_fastq.c src/fast_reader.c test/read_source_gzip_test.c test/framework/temp_path.h test/gzip_test_util.h $(FAST_READER_TEST_HDRS) $(FAST_READER_TEST_DEP) $(FLAGS_STAMP)
	$(CC) -O2 -Isrc -Wall -Wextra $(FAST_READER_TEST_INC) test/read_source_gzip_test.c src/read_source.c src/gzip_index.c src/fr_fastq.c src/fast_reader.c $(FAST_READER_TEST_LIB) $(FAST_READER_TEST_ZLIBNG) -ldeflate -o $@

# kvec_alloc_fail_test -- forces the backing realloc to fail and asserts kvec.h's
# growth macros abort loudly (SIGABRT + an out-of-memory diagnostic) instead of
# leaking the old buffer and writing through the NULL that realloc returns.
# Header-only (kvec.h is standalone), so it links no bwa-mem3 objects, needs no
# index, and runs on every CI row. Forked: the abort is contained so the parent
# asserts *how* the child died -- a regression (a NULL-deref SIGSEGV, or silent
# continuation) fails the test rather than taking the process down with it.
kvec_alloc_fail_test: test/kvec_alloc_fail_test.c src/kvec.h
	$(CC) -O2 -Wall -Wextra -Isrc test/kvec_alloc_fail_test.c -o $@
# klib_alloc_fail_test -- the same contract for the other vendored klib headers
# (kbtree.h, kseq.h, ksort.h): force a calloc, a malloc and a realloc guard
# across the three headers to fail (fail-once, so a downstream guard can't mask
# a deleted one) and assert the header's self-contained guard aborts with an
# out-of-memory diagnostic instead of writing through NULL. Header-only and
# forked like the kvec test.
# -Wno-unused-function: the KBTREE_INIT/KSEQ_INIT expansions define static
# accessors the test never calls.
klib_alloc_fail_test: test/klib_alloc_fail_test.c src/kbtree.h src/kseq.h src/ksort.h
	$(CC) -O2 -Wall -Wextra -Wno-unused-function -Isrc test/klib_alloc_fail_test.c -o $@
# mimalloc_free_before_init_test -- issue #781; see the test's header. It has a
# body only on Linux with USE_MIMALLOC=1 (the static override and ELF's
# .preinit_array); any other build compiles a stub that prints SKIP, so it is
# safe to build and run everywhere. $(FLAGS_STAMP) is a prerequisite because
# USE_MIMALLOC selects the body: it changes CPPFLAGS (-DUSE_MIMALLOC=1), so
# switching it rewrites the stamp and rebuilds this test, instead of keeping a
# stub under USE_MIMALLOC=1 or the real test under USE_MIMALLOC=0.
mimalloc_free_before_init_test: test/mimalloc_free_before_init_test.c $(FLAGS_STAMP) $(if $(filter 1,$(USE_MIMALLOC)),$(MIMALLOC_LIB))
	$(CC) -O2 -Wall -Wextra $(if $(filter 1,$(USE_MIMALLOC)),-DUSE_MIMALLOC=1 -I$(MIMALLOC_SRC)/include) test/mimalloc_free_before_init_test.c $(MIMALLOC_LDFLAGS) -lpthread -o $@

test/shm_pack_round_trip_test.o: test/shm_pack_round_trip_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Run the in-tree tests via the unit-test harness in test/, plus the
# standalone regressions. shm_pack_round_trip_test runs via
# test/shm_pack_round_trip_test.sh which builds the phiX index first;
# invoked from test/run_unit_tests.sh.
#
# The standalone tests are RUN by looping over the same
# STANDALONE_TESTS_IN_TEST_TARGET that supplies the prerequisites, rather than
# from a second hand-maintained list: a name added to STANDALONE_TESTS would
# otherwise be built here and then silently never executed. The `echo` keeps the
# per-test line the unrolled form got from make's own recipe echoing.
#
# Note: depends on `bwa-mem3` so version_banner.sh has a binary to grep —
# previously `test:` only built the test harness binaries, not the main
# executable.
test: test-binaries $(STANDALONE_TESTS_IN_TEST_TARGET) kvec_alloc_fail_test klib_alloc_fail_test mimalloc_free_before_init_test cohort_border_test read_source_test bgzf_block_walk_test gzip_index_test gzip_index_cli_test read_source_gzip_test bwa-mem3
	env -u BWA3_COMPACT_OCC ./test/bwa_mem3_tests_unit
	env -u BWA3_COMPACT_OCC ./test/bwa_mem3_tests_integration
	BWA3_COMPACT_OCC=1 ./test/bwa_mem3_tests_unit
	BWA3_COMPACT_OCC=1 ./test/bwa_mem3_tests_integration
	BWA3_BSW_EXACT_STOP=1 bash test/run_unit_shards.sh ./test/bwa_mem3_tests_integration -tc='exact lane stop*'
	BWA3_BSW_EXACT_STOP=0 bash test/run_unit_shards.sh ./test/bwa_mem3_tests_integration -tc='exact lane stop*'
	MEM_SYNTH_REF=./test/mem_synth_ref ./test/regression/mem_synth_ref_check.sh
	for t in $(STANDALONE_TESTS_IN_TEST_TARGET); do echo "./$$t"; env -u BWA3_COMPACT_OCC ./$$t || exit 1; done
	./kvec_alloc_fail_test
	./klib_alloc_fail_test
	./mimalloc_free_before_init_test
	./cohort_border_test
	./read_source_test
	./bgzf_block_walk_test
	./gzip_index_test
	./gzip_index_cli_test
	./read_source_gzip_test
	BWA_MEM3=./bwa-mem3 ./test/regression/version_banner.sh
	./test/regression/version_script.sh
	if [ -z "$(TESTING_BUILD)" ]; then BWA_MEM3=./bwa-mem3 ./test/regression/dist_objects_unlinked.sh; \
	else echo "SKIP: dist_objects_unlinked.sh checks a default build only (TESTING_BUILD is set)"; fi
	BWA_MEM3="$(CURDIR)/bwa-mem3" ./test/regression/meth_index_output.sh
	BWA_MEM3="$(CURDIR)/bwa-mem3" ./test/regression/index_budget_preflight.sh
	BWA_MEM3="$(CURDIR)/bwa-mem3" ./test/regression/index_overwrite.sh
	BWA_MEM3="$(CURDIR)/bwa-mem3" FIXTURES=./test/fixtures ./test/regression/mem_output_alias.sh
	BWA_MEM3="$(CURDIR)/bwa-mem3" FIXTURES=./test/fixtures ./test/regression/fastq_list_cli.sh
	BWA_MEM3="$(CURDIR)/bwa-mem3" ./test/regression/fastq_list_identity.sh
	BWA_MEM3="$(CURDIR)/bwa-mem3" ./test/regression/index_set_consistency.sh
	BWA_MEM3="$(CURDIR)/bwa-mem3" ./test/regression/index_batched_sort.sh
	BWA_MEM3="$(CURDIR)/bwa-mem3" ./test/regression/index_fasta_whitespace.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/meth_rescue_batched_identical.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/meth_s1_text_identity.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/repeat_chain_extension_window.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/seed_scratch_mixed_blocks.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/thp_check_smoke.sh
	BWA_MEM3=./bwa-mem3 FIXTURES=./test/fixtures ./test/regression/bam_writer_fault_injection.sh
	./test/help_prescan_test.sh --list-only
	./test/regression/mem_cli_selftest.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/mem_cli_basics.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/mem_io_cli.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/mem_seed_cli.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/mem_extend_cli.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/mem_pair_cli.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/pestat_insert_size_file.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/verbose_debug_whole_lines.sh
	d="$$(mktemp -d)" && { BWA_MEM3="$(CURDIR)/bwa-mem3" COMPACT_OCC_SYN_FA="$(CURDIR)/test/fixtures/synthetic_1mb.fa" \
		COMPACT_OCC_PHIX_FA="$(CURDIR)/test/fixtures/phix.fa" \
		COMPACT_OCC_WORK_DIR="$$d" ./test/regression/compact_occ_byte_identity.sh; s=$$?; rm -rf "$$d"; exit $$s; }
	d="$$(mktemp -d)" && { BWA_MEM3="$(CURDIR)/bwa-mem3" LOW_MEMORY_SYN_FA="$(CURDIR)/test/fixtures/synthetic_1mb.fa" \
		LOW_MEMORY_PHIX_FA="$(CURDIR)/test/fixtures/phix.fa" \
		LOW_MEMORY_WORK_DIR="$$d" ./test/regression/low_memory_byte_identity.sh; s=$$?; rm -rf "$$d"; exit $$s; }
	d="$$(mktemp -d)" && { BWA_MEM3="$(CURDIR)/bwa-mem3" XBATCH_SYN_FA="$(CURDIR)/test/fixtures/synthetic_1mb.fa" \
		XBATCH_WORK_DIR="$$d" ./test/regression/xbatch_identity.sh; s=$$?; rm -rf "$$d"; exit $$s; }
	BWA_MEM3=./bwa-mem3 ./test/regression/rescue_gar_capacity.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/rescue_long_window.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/rescue_i16_saturation.sh
	BWA_MEM3=./bwa-mem3 ./test/regression/rescue_gap_costs.sh
	d="$$(mktemp -d)" && { BWA_MEM3="$(CURDIR)/bwa-mem3" VALGRIND_PHIX_FA="$(CURDIR)/test/fixtures/phix.fa" \
		VALGRIND_WORK_DIR="$$d" ./test/regression/valgrind_rescue_smoke.sh; s=$$?; rm -rf "$$d"; exit $$s; }
	./test/regression/ndebug_gate_lint_selftest.sh
	./test/regression/ndebug_gate_lint.sh
	./test/regression/simd_aligned_load_lint_selftest.sh
	./test/regression/simd_aligned_load_lint.sh
	./test/regression/calloc_interpose_flag_lint_selftest.sh
	./test/regression/calloc_interpose_flag_lint.sh
	./test/regression/debug_macro_flag_lint_selftest.sh
	./test/regression/debug_macro_flag_lint.sh
	./test/regression/time_command_selftest.sh
	bash ./test/regression/mpi_build_config.sh
	bash ./test/run_unit_tests_selftest.sh
	./test/regression/shell_lint_selftest.sh
	./test/regression/shell_lint.sh
	./test/regression/regression_coverage_lint_selftest.sh
	./test/regression/regression_coverage_lint.sh
	./test/regression/readme_contract_lint_selftest.sh
	./test/regression/readme_contract_lint.sh
	./test/regression/release_split_lint_selftest.sh
	./test/regression/release_split_lint.sh

# Shell lint on its own, and its autofix. Separate from `test` because the
# whole point is to run them without a build: both are source-only and finish
# in seconds, so `make shell-fix` is the answer to a red shell-lint job.
# Both no-op with a visible SKIP when shellcheck/shfmt are not installed.
.PHONY: shell-lint shell-fix
shell-lint:
	./test/regression/shell_lint_selftest.sh
	./test/regression/shell_lint.sh

shell-fix:
	./test/regression/shell_lint.sh --fix

# Regression tests that require a binary built with TESTING_BUILD=1
# (enables the BWAMEM3_TESTING_HOST_TIER, BWAMEM3_TESTING_WRITE_DELAY_MS,
# BWAMEM3_TESTING_HOLD_LAST_ITEM, BWAMEM3_TESTING_READ_ID_BASE and
# BWAMEM3_TESTING_ITEM_LOG env-var injection hooks, and the BWAMEM3_TESTING_DIST
# single-process driver of a split run; in bwa-mem3.mpi,
# BWAMEM3_TESTING_MPI_KEEP_TMP_ON_TERM, used by mpi_identity.sh). Not invoked by
# the default `test` target because it requires a non-production build.
# CI invokes this target on the canonical row, after rebuilding in-row with
# TESTING_BUILD=1 (see "SIMD floor enforcement" in .github/workflows/ci.yml).
# test/regression/regression_coverage_lint.sh is the backstop: it ignores
# comments, so the step's explanatory prose naming host_floor_enforce.sh no
# longer stands in for the invocation, and deleting the `make test-injection`
# line turns the lint red.
test-injection: bwa-mem3
	BWA_MEM3_TESTING=./bwa-mem3 INJECTED_TIER=sse41 PARITY_FA=/dev/null \
		./test/regression/host_floor_enforce.sh
	BWA_MEM3_TESTING=./bwa-mem3 ./test/regression/stream_output_order.sh
	BWA_MEM3_TESTING=./bwa-mem3 ./test/regression/item_hooks.sh
	BWA_MEM3_TESTING=./bwa-mem3 ./test/regression/dist_subset_identity.sh

# The MPI flavour against the default binary built from the same tree: 1 to 4
# ranks must write what one process writes (test/regression/mpi_identity.sh).
# Needs an MPI launcher: MPIRUN (default mpirun) and MPIRUN_FLAGS are passed
# through from the environment. Not part of `test`, which needs no MPI.
test-mpi: bwa-mem3 $(MPI_EXE)
	BWA_MEM3=./bwa-mem3 BWA_MEM3_MPI=./$(MPI_EXE) ./test/regression/mpi_identity.sh

test/kswv_nrow_zero_test.o: test/kswv_nrow_zero_test.cpp
	$(CXX) -c $(BASE_CXXFLAGS) -march=native $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Carries -Iext so the doctest-based test resolves `#include "doctest/doctest.h"`
# (matching test/unit/*; -Iext/doctest would shadow the C++ <version> header).
# kswv_nrow_zero_test does not use doctest, hence its rule above omits this.
test/kswv_freed_cell_test.o: test/kswv_freed_cell_test.cpp
	$(CXX) -c $(BASE_CXXFLAGS) -march=native $(CPPFLAGS) $(INCLUDES) -Iext $(DEPFLAGS) $< -o $@

# x86_soa_pack.h byte-identity vs the scalar SoA fill: header-only, so it links
# nothing from libbwa.a. -march=native so W == 64 is instantiated exactly when
# the host has AVX-512BW; on a host without AVX2 the header is empty and the
# binary records the skip. Carries -Iext for doctest like kswv_freed_cell_test.
x86_soa_pack_test: test/x86_soa_pack_test.o
	$(CXX) $(BASE_CXXFLAGS) -march=native $(LDFLAGS) test/x86_soa_pack_test.o -o $@
test/x86_soa_pack_test.o: test/x86_soa_pack_test.cpp test/guarded_seq_test_util.h
	$(CXX) -c $(BASE_CXXFLAGS) -march=native $(CPPFLAGS) $(INCLUDES) -Iext $(DEPFLAGS) $< -o $@

test/bandedswa_padding_test.o: test/bandedswa_padding_test.cpp
	$(CXX) -c $(BASE_CXXFLAGS) -march=native $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/bandedswa_highzdrop_seed_test.o: test/bandedswa_highzdrop_seed_test.cpp
	$(CXX) -c $(BASE_CXXFLAGS) -march=native $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/bandedswa_negative_h0_test.o: test/bandedswa_negative_h0_test.cpp
	$(CXX) -c $(BASE_CXXFLAGS) -march=native $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/bandedswa_high_h0_zdrop_test.o: test/bandedswa_high_h0_zdrop_test.cpp
	$(CXX) -c $(BASE_CXXFLAGS) -march=native $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Must be built -march=native like its sibling banded-SW tests: it links against
# src/bandedSWA.native.o (host SIMD widths), and getScores8/16 write padding
# lanes sized by SIMD_WIDTH8/16. The generic .cpp.o rule would compile this TU at
# the baseline (SSE4.1, width 16), so on an AVX2/AVX-512 host the native kernel
# would write padding beyond the test's baseline-sized allocation -- an OOB
# access. Compiling the test at -march=native keeps its widths in lockstep.
test/kernel_padded_lane_uninit_test.o: test/kernel_padded_lane_uninit_test.cpp
	$(CXX) -c $(BASE_CXXFLAGS) -march=native $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/shm_section_find_test.o: test/shm_section_find_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/detect_sa_compx_test.o: test/detect_sa_compx_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/shm_lock_destroy_test.o: test/shm_lock_destroy_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/shm_stage_test.o: test/shm_stage_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/shm_seed_jump_test.o: test/shm_seed_jump_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/shm_span_alloc_test.o: test/shm_span_alloc_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/shm_fallback_layout_test.o: test/shm_fallback_layout_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/shm_thp_advise_test.o: test/shm_thp_advise_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/index_load_timing_test.o: test/index_load_timing_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/kt_for_pool_test.o: test/kt_for_pool_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/srtgg_grow_multi_test.o: test/srtgg_grow_multi_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/kopen_pipe_status_test.o: test/kopen_pipe_status_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/cli_arg_safety_test.o: test/cli_arg_safety_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/pwrite_all_status_test.o: test/pwrite_all_status_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/bns_zero_calloc_test.o: test/bns_zero_calloc_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CALLOC_INTERPOSE_CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Header-only: exercises BamRecScratch::grow() geometric growth. Uses no lib
# symbols (POD kstring_t + malloc/free), so it links against libc alone.
bam_rec_scratch_test: test/bam_rec_scratch_test.o
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) $(LDFLAGS) test/bam_rec_scratch_test.o -o $@

test/bam_rec_scratch_test.o: test/bam_rec_scratch_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

test/err_fgets_eof_test.o: test/err_fgets_eof_test.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $(DEPFLAGS) $< -o $@

# Archive both the baseline (unmangled) kernel objects from $(OBJS) and the
# per-tier (mangled) objects from $(KERNEL_TIER_OBJS) into libbwa.a. The
# duplication with $(KERNEL_TIER_OBJS_LINK) on the all-single recipe is
# intentional: legacy single-arch builds (`make arch=avx2`, `make arch=sse41`,
# etc.) link only libbwa.a on the binary line and rely on libbwa.a to satisfy
# simd_dispatch.o's references to make_kswv_kernel_<tier>, ksw_*_<tier>, and
# sam_encode_*_<tier>. Dropping per-tier objects from libbwa.a breaks those
# matrix rows. On arm64 $(KERNEL_TIER_OBJS) is empty.
#
# The archive also depends on the list of its members, kept in a stamp like
# $(FLAGS_STAMP): switching to a commit that adds a source whose object is already
# there, older than the archive (left from an earlier visit), would otherwise keep
# an archive without it. `ar r` never drops a member, hence the rm.
OBJS_STAMP = .build-objs
OBJS_SIG = $(OBJS) $(KERNEL_TIER_OBJS)
export OBJS_SIG
$(OBJS_STAMP): FORCE
	@printf '%s\n' "$$OBJS_SIG" > $@.tmp
	@if ! cmp -s $@.tmp $@ 2>/dev/null; then mv $@.tmp $@; else rm -f $@.tmp; fi

$(BWA_LIB):$(OBJS) $(KERNEL_TIER_OBJS) $(OBJS_STAMP)
	rm -f $(BWA_LIB)
	$(AR) rcs $(BWA_LIB) $(OBJS) $(KERNEL_TIER_OBJS)

# htslib: minimal configure (no lzma/bz2/curl/S3/GCS/plugins), zlib only.
# Guard on config.mk (only created by ./configure) rather than Makefile, which
# is checked into the htslib tree and would make the guard a no-op.
# Guard: htslib's configure installs htscodecs.mk as a symlink to
# htscodecs_bundled.mk, and htslib's own `htscodecs.mk:` recipe regenerates
# the file by writing THROUGH that symlink. GNU make remakes included
# makefiles even under -n, so a `make -B` (or -B -n) that recurses into
# ext/htslib overwrites htscodecs_bundled.mk with a 3-line stub; the next
# libhts.a then silently lacks the htscodecs objects and the final link of
# bwa-mem3 fails on undefined rans_*/tok3_* symbols, far from the cause.
# Fail here instead, with the fix.
# One shell statement, used twice in the $(HTS_LIB) recipe and by the
# check-htscodecs-fragment target below. Only active once configure has
# turned htscodecs.mk into a symlink; a fresh checkout has a regular file
# there and nothing to check.
HTSCODECS_FRAGMENT_CHECK = if [ -L ext/htslib/htscodecs.mk ] && \
    ! grep -q '^HTSCODECS_OBJS' ext/htslib/htscodecs_bundled.mk 2>/dev/null; then \
    echo "ERROR: ext/htslib/htscodecs_bundled.mk has been overwritten (it no longer defines HTSCODECS_OBJS)."; \
    echo "  htslib's htscodecs.mk recipe wrote through the configure-made symlink, usually after a 'make -B'."; \
    echo "  Restore it with: git -C ext/htslib checkout -- htscodecs_bundled.mk   (or: git submodule update --force ext/htslib), then re-run make"; \
    exit 1; \
fi

# The fragment guard is an order-only prerequisite (check-htscodecs-fragment): it
# fires whenever $(HTS_LIB) is CONSIDERED -- including when libhts.a is up to date
# but incomplete (a corrupted htscodecs_bundled.mk), where the recipe below is
# skipped entirely -- without marking the archive out of date or rerunning the
# sub-make. It runs again at the end of the recipe (a clobber the sub-make just
# performed, e.g. under this very `make -B`), so a failure is reported here, next
# to its cause, rather than as missing rans/tok3 symbols at the final link.
#
# GNU make runs any recipe line containing $(MAKE) even under -n (the recursion
# convention) while skipping the @-prefixed fragment check below it. During a
# dry run that would let the htslib sub-make clobber htscodecs_bundled.mk with
# neither guard firing. DRY_RUN detects -n at parse time so the recursion is
# dropped from the recipe: a dry run then performs no sub-make and no clobber.
DRY_RUN := $(findstring n,$(firstword -$(MAKEFLAGS)))

# Shell fragment shared by the three source stamps: sets src to the checked-out
# commit of submodule $(1) or, when it has no git metadata or git fails there (a
# copied tree whose .git file points nowhere, git refusing a directory it calls
# dubious), to the line of header $(2) that defines $(3). Git's repository
# variables (GIT_DIR and the rest, as `git rev-parse --local-env-vars` lists them)
# are cleared first: inherited from a caller such as a git hook, they would make
# git report the parent repository's commit. A git failure is reported, because
# the version line misses bumps between releases.
SOURCE_ID = src=; unset $$(git rev-parse --local-env-vars 2>/dev/null); \
	if [ -e $(1)/.git ]; then \
		src=$$(git -C $(1) rev-parse HEAD 2>/dev/null) || src=; \
		[ -n "$$src" ] || echo "warning: git rev-parse HEAD failed in $(1); recording the $(3) line of $(2) instead, which misses bumps between releases" >&2; \
	fi; \
	[ -n "$$src" ] || src=$$(grep '^\#define $(3) ' $(2))

# Same source stamp as $(MIMALLOC_STAMP) below, for htslib: its submodule commit
# (see SOURCE_ID), the commit of its nested htscodecs submodule, and the configure
# options. When it changes, config.mk and the archive are removed, so the recipe
# below reruns configure and rebuilds the archive, which then ends up newer than
# the stamp. They are removed before the new stamp is moved into place: a run
# interrupted in between leaves the old stamp, so the next run removes them
# again rather than recording flags the kept config.mk never applied. It sits in
# ext/, not ext/htslib, so it never shows as untracked
# content in the submodule. Being reached from the -include'd htslib_static.mk, it
# would be remade for real even under -n, so a dry run drops its recipe too
# (DRY_RUN above), as the CMake stamps below do.
HTS_STAMP = ext/.htslib-source
HTS_CONFIGURE_FLAGS = --disable-lzma --disable-libcurl --disable-gcs \
                      --disable-s3 --disable-plugins --disable-bz2
$(HTS_STAMP): FORCE
ifeq ($(DRY_RUN),)
	@if [ -f ext/htslib/htslib/hts.h ]; then \
		$(call SOURCE_ID,ext/htslib,ext/htslib/htslib/hts.h,HTS_VERSION); \
		codecs=; [ ! -e ext/htslib/htscodecs/.git ] || codecs=$$(git -C ext/htslib/htscodecs rev-parse HEAD 2>/dev/null) || codecs=; \
		printf '%s\n' "$$src" "$$codecs" '$(strip $(HTS_CONFIGURE_FLAGS))' > $@.tmp; \
		if ! cmp -s $@.tmp $@ 2>/dev/null; then rm -f ext/htslib/config.mk $(HTS_LIB) && mv $@.tmp $@; \
		else rm -f $@.tmp; fi; \
	fi
endif

# autoreconf backs up each generated file it replaces as <file>~ (configure~ and
# config.h.in~ after a bump that changes configure.ac; the aux scripts when a newer
# autoconf updates them). htslib's .gitignore does not cover those, so they are
# removed here, or a bump would leave untracked files in the submodule. The suffix
# is pinned because autoreconf takes it from SIMPLE_BACKUP_SUFFIX when that is set.
HTS_AUTORECONF_BACKUPS = configure~ config.h.in~ config.guess~ config.sub~ install-sh~
$(HTS_LIB): $(HTS_STAMP) | check-htscodecs-fragment
ifeq ($(DRY_RUN),)
	cd ext/htslib && \
	    ([ -f config.mk ] || (SIMPLE_BACKUP_SUFFIX='~' autoreconf -i && rm -f $(HTS_AUTORECONF_BACKUPS) && \
	        ./configure $(HTS_CONFIGURE_FLAGS))) && \
	    $(MAKE) libhts.a htslib_static.mk
endif
	@$(HTSCODECS_FRAGMENT_CHECK)

# Standalone entry point for the same check (test/regression/make_htscodecs_guard.sh).
.PHONY: check-htscodecs-fragment
check-htscodecs-fragment:
	@$(HTSCODECS_FRAGMENT_CHECK)

# Companion to the `-include ext/htslib/htslib_static.mk` near LIBS:
# declare the include file as a target with a non-empty recipe so GNU
# Make's "remade-makefiles" restart loop fires on the first parse,
# builds $(HTS_LIB) (which generates htslib_static.mk as a side effect
# of the `make libhts.a htslib_static.mk` invocation above), then
# re-parses this Makefile so HTSLIB_static_LIBS / HTSLIB_static_LDFLAGS
# resolve in time for the link recipe. `@:` is required -- without a
# recipe, Make doesn't consider the include file "remade" and skips
# the restart, leaving the include variables empty at link time.
# Must be placed after the default goal (myall / all) so it doesn't
# accidentally become the default goal of `make` with no arguments.
#
# Not declared for a goal list of clean and print-* targets only, which link
# nothing: without the rule the -include just reads the file when it is there.
# With it, a stale $(HTS_STAMP) after a submodule bump would make `make clean`
# (or `make print-OBJS`) reconfigure and rebuild htslib first, and a fresh tree
# would build htslib just to print a variable.
HTS_STATIC_MK_GOALS := $(filter-out $(FLOOR_EXEMPT_GOALS) print-%,$(MAKECMDGOALS))
ifneq ($(if $(strip $(MAKECMDGOALS)),$(strip $(HTS_STATIC_MK_GOALS)),default),)
ext/htslib/htslib_static.mk: $(HTS_LIB)
	@:
endif

# libsais: compile the two C sources we use (libsais.c + libsais64.c) as
# plain .o files. OpenMP enabled via LIBSAIS_OPENMP so libsais64_gsa_omp
# can run parallel induced-sorting.
#
# CFLAGS / CPPFLAGS / ASAN_FLAGS are forwarded so that ASAN builds
# instrument libsais and so that package-manager-supplied flags
# (Conda/Homebrew/distro) reach the libsais TU. LIBSAIS_CFLAGS is appended
# last so its -O3/-std=c99 take precedence over any user override.
#
# $(DEPFLAGS) applies here too: libsais64.c includes libsais.h, so a submodule
# bump touching only a shared header would otherwise leave one of the two SA
# objects compiled against the old one. The .d files land inside ext/libsais
# beside the .o files that are already there, and `clean` removes both.
$(LIBSAIS_DIR)/src/%.o: $(LIBSAIS_DIR)/src/%.c
	@if [ ! -f $(LIBSAIS_DIR)/include/libsais64.h ]; then \
	    echo "ERROR: $(LIBSAIS_DIR) is empty. Run: git submodule update --init --recursive"; \
	    exit 1; \
	fi
	@if [ "$(UNAME_S)" = "Darwin" ] && [ -z "$(strip $(LIBOMP_PREFIX))" ]; then \
	    echo "ERROR: libomp not found. Install with 'brew install libomp', or set LIBOMP_PREFIX to its install prefix."; \
	    exit 1; \
	fi
	$(CC) -c $(CPPFLAGS) $(CFLAGS) $(LTO_CFLAGS) $(ASAN_FLAGS) $(LIBSAIS_CFLAGS) $(LIBSAIS_OPENMP_CFLAGS) $(DEPFLAGS) $< -o $@

# Records which mimalloc source the cached build tree was made from: the
# checked-out submodule commit (or, with no git metadata, e.g. a source tarball,
# or when git fails there, the MI_MALLOC_VERSION line of its header; see
# SOURCE_ID) plus the CMake flags. Rewritten only when that changes, the same
# write-only-if-changed trick as $(FLAGS_STAMP), so
# bumping the submodule (`git submodule update`) rebuilds the library instead of
# relinking the old one. With the submodule not checked out it writes nothing,
# and the rule below prints the submodule hint. Skipped under -n (DRY_RUN): a dry
# run would otherwise take the FORCE'd stamp as remade, count the library out of
# date, and run the recipe's cmake and $(MAKE) line for real, since make runs any
# line naming $(MAKE) even under -n. The library rule drops that line under -n as
# well, for a library that is out of date anyway (one built before the stamp
# existed has no stamp).
MIMALLOC_STAMP = $(MIMALLOC_BUILD)/.bwa-mem3-source
$(MIMALLOC_STAMP): FORCE
ifeq ($(DRY_RUN),)
	@if [ -f $(MIMALLOC_SRC)/CMakeLists.txt ]; then \
		mkdir -p $(MIMALLOC_BUILD); \
		$(call SOURCE_ID,$(MIMALLOC_SRC),$(MIMALLOC_SRC)/include/mimalloc.h,MI_MALLOC_VERSION); \
		printf '%s\n' "$$src" '$(strip $(MIMALLOC_CMAKE_FLAGS))' > $@.tmp; \
		if ! cmp -s $@.tmp $@ 2>/dev/null; then mv $@.tmp $@; else rm -f $@.tmp; fi; \
	fi
endif

# Build mimalloc via its own CMake system and cache the build tree under
# ext/mimalloc/build. Runs when the library is missing or $(MIMALLOC_STAMP)
# changed; it then starts from an empty build tree (keeping only the stamp), so
# a CMake cache from another mimalloc version is never reused. USE_MIMALLOC=0
# consumers simply don't depend on it.
$(MIMALLOC_LIB): $(MIMALLOC_STAMP)
	@if [ ! -f $(MIMALLOC_SRC)/CMakeLists.txt ]; then \
		echo "ERROR: $(MIMALLOC_SRC) is empty. Run: git submodule update --init --recursive"; \
		exit 1; \
	fi
ifeq ($(DRY_RUN),)
	find $(MIMALLOC_BUILD) -mindepth 1 -maxdepth 1 ! -name $(notdir $(MIMALLOC_STAMP)) -exec rm -rf {} +
	cd $(MIMALLOC_BUILD) && cmake $(MIMALLOC_CMAKE_FLAGS) .. && $(MAKE)
endif

# Same source stamp as $(MIMALLOC_STAMP), for zlib-ng (with no git metadata, or
# when git fails there, the ZLIBNG_VERSION line of its header template), skipped
# under -n the same way.
ZLIBNG_STAMP = $(ZLIBNG_BUILD)/.bwa-mem3-source
$(ZLIBNG_STAMP): FORCE
ifeq ($(DRY_RUN),)
	@if [ -f $(ZLIBNG_SRC)/CMakeLists.txt ]; then \
		mkdir -p $(ZLIBNG_BUILD); \
		$(call SOURCE_ID,$(ZLIBNG_SRC),$(ZLIBNG_SRC)/zlib-ng.h.in,ZLIBNG_VERSION); \
		printf '%s\n' "$$src" '$(strip $(ZLIBNG_CMAKE_FLAGS))' > $@.tmp; \
		if ! cmp -s $@.tmp $@ 2>/dev/null; then mv $@.tmp $@; else rm -f $@.tmp; fi; \
	fi
endif

# Build zlib-ng via its own CMake system, mirroring the mimalloc rule above
# (including the empty build tree when $(ZLIBNG_STAMP) changed). Caches the
# build tree under ext/zlib-ng/build; produces libz-ng.a (zng_* symbols) plus
# the generated zconf-ng.h / zlib_name_mangling-ng.h headers in the build dir.
# Only depended on when ZLIBNG_USE_VENDORED=1 (the default).
$(ZLIBNG_LIB): $(ZLIBNG_STAMP)
	@if [ ! -f $(ZLIBNG_SRC)/CMakeLists.txt ]; then \
		echo "ERROR: $(ZLIBNG_SRC) is empty. Run: git submodule update --init --recursive"; \
		exit 1; \
	fi
ifeq ($(DRY_RUN),)
	find $(ZLIBNG_BUILD) -mindepth 1 -maxdepth 1 ! -name $(notdir $(ZLIBNG_STAMP)) -exec rm -rf {} +
	cd $(ZLIBNG_BUILD) && cmake $(ZLIBNG_CMAKE_FLAGS) .. && $(MAKE)
endif

clean: pgo-clean profile-clean lto-clean
	rm -fr src/*.o src/*.d src/version.h test/*.o test/*.d $(FLAGS_STAMP) $(OBJS_STAMP) $(BWA_LIB) $(EXE) $(STANDALONE_TESTS) kvec_alloc_fail_test klib_alloc_fail_test mimalloc_free_before_init_test cohort_border_test read_source_test bgzf_block_walk_test gzip_index_test gzip_index_cli_test read_source_gzip_test rescue_band_harness rescue_band_kernel_eq rescue_prune_eq bwa-mem3.arm64 \
	    bseq_read_pe_oob_test bseq_read_comment_copy_test bseq_read_truncated_gzip_test \
	    fr_fastq_src_test fr_fastq_diff_test fast_reader_selftest fr_fastq_bench
	rm -f $(MPI_EXE) $(MPI_FLAGS_STAMP) $(MPI_LINK_STAMP)
	rm -f $(LIBSAIS_OBJS) $(LIBSAIS_OBJS:.o=.d)
	rm -f src/*.gcno src/*.gcda
	$(MAKE) -C test clean
	-[ -f ext/htslib/config.mk ] && cd ext/htslib && $(MAKE) distclean
	rm -f $(HTS_STAMP) $(HTS_STAMP).tmp
	rm -rf $(MIMALLOC_BUILD)
	rm -rf $(ZLIBNG_BUILD)

# ----------------------------------------------------------------------------
# Documentation (mdbook). See docs/superpowers/specs/ for design.
# ----------------------------------------------------------------------------

# Sub-commands whose --help is captured into docs/_generated/cli/.
#
# The capture below strips or normalizes every HOST-dependent line, so the
# committed snippets are reproducible on any machine and the CI drift check
# (`git diff --exit-code docs/_generated/`) stays meaningful. Dropped outright:
# timing, launcher chatter, and [W:: warnings — none of which are part of the
# documented output. Normalized to a placeholder (kept, because they ARE part
# of the canonical output documented in docs/src/cli/version.md, which includes
# this capture as its synopsis):
#   - the version line (from scripts/version.sh),
#   - the `Compiler:` line (`version` reports the toolchain that built the
#     binary, so it reads `clang X.Y.Z` locally and `gcc X.Y.Z` on a g++ CI
#     runner),
#   - the `PGO:` line (the committed profile's id for this arch, or off),
#   - the `SIMD floor:` / `SIMD runtime:` lines (vary by build arch and host
#     CPU: avx2/avx512bw on x86, neon on arm64).
# Any future host-dependent line must be added here too.
DOCS_CLI_SUBCMDS := index gzip-index mem shm re-sa tsa16 pestat version

docs:
	cd docs && mdbook build

docs-serve:
	cd docs && mdbook serve --open

docs-cli: $(EXE)
	@mkdir -p docs/_generated/cli
	@for sub in $(DOCS_CLI_SUBCMDS); do \
		echo "  CAPTURE  docs/_generated/cli/$$sub.txt"; \
		./$(EXE) $$sub --help 2>&1 \
			| sed -e 's/[[:space:]]*$$//' \
			| grep -v '^Total time taken:' \
			| grep -v '^Looking to launch ' \
			| grep -v '^Launching executable ' \
			| grep -v '^\[W::' \
			| awk '/^v?[0-9]+\.[0-9]+/ {print "v<MAJOR.MINOR>-<N>-g<COMMIT>"; next} \
			       /^Compiler: / {print "Compiler: <TOOLCHAIN> <VERSION>"; next} \
			       /^PGO: / {print "PGO: <ARCH>-<PROFILE-SHA>|off|custom"; next} \
			       /^SIMD floor: / {print "SIMD floor: <FLOOR-TIER> (<HOST-CLASS>); kernels: <KERNEL-LIST>"; next} \
			       /^SIMD runtime: / {print "SIMD runtime: <RUNTIME-TIER> (<FORCE-TIER-STATE>)"; next} {print}' \
			> docs/_generated/cli/$$sub.txt; \
	done

# The BWA3_RESCUE_* knob table of the rescue developer-guide page, rendered from the knob list in
# src/rescue_env.h; test/regression/rescue_docs_lint.sh fails when the committed copy is stale.
docs-rescue-knobs:
	@mkdir -p docs/_generated/rescue
	@echo "  RENDER   docs/_generated/rescue/knobs.md"
	@bash scripts/rescue_knobs.sh > docs/_generated/rescue/knobs.md

docs-clean:
	rm -rf docs/book

docs-install-tools:
	cargo install mdbook --version 0.5.2 --locked
	cargo install mdbook-mermaid --version 0.17.0 --locked
	# Broken-link checker backend (see docs/book.toml). The mdbook-linkcheck2
	# fork supports mdBook 0.5; the original mdbook-linkcheck does not.
	cargo install mdbook-linkcheck2 --version 0.12.2 --locked

# Profile-Guided Optimization (PGO) targets: train and build your own profile.
# (The committed profiles in pgo/ are used by every build; see PGO= above.)
#
#   make pgo-generate && <run a training workload> && make pgo-use
#   scripts/pgo-train.sh MANIFEST     # what refreshes the committed profiles
#
# Without PGO_ARCH the instrumented and optimized binaries are the default
# build: the x86 multi-tier binary (BASELINE_ARCH non-kernel TUs plus every
# kernel tier, runtime dispatch), or arm64 on ARM. PGO_ARCH=<arch> (the values
# of the top-level `arch=` knob: avx2, avx512bw, native, ...) builds with that
# arch= instead; on x86 that sets the non-kernel baseline only, and the binary
# still links every kernel tier and dispatches at run time:
#   default (x86)   -> bwa-mem3.pgo-instr,          bwa-mem3.pgo
#   PGO_ARCH=arm64  -> bwa-mem3.pgo-instr,          bwa-mem3.pgo  (the ARM default)
#   PGO_ARCH=avx2   -> bwa-mem3.pgo-instr.avx2,     bwa-mem3.pgo.avx2
# Profiles go to PGO_PROFILE_DIR (default pgo_profiles/; not PGO_DIR, the
# committed profiles), written there by absolute path whatever directory the
# training runs in. pgo-generate first removes the raw profiles a previous
# instrumented build left there, so pgo-use merges only this build's. The
# directory goes onto every compile line unquoted, so pgo-generate refuses one
# whose absolute path holds whitespace (a checkout path with a space: set an
# absolute PGO_PROFILE_DIR without one), and pgo-merge / pgo-use one whose own
# value does.
#
# Clang writes .profraw files and reads only a merged .profdata, so with clang
# pgo-use first (its pgo-merge step, before it removes any object) merges
# $(PGO_PROFILE_DIR)/*.profraw into
# $(PGO_PROFILE_DIR)/default.profdata with llvm-profdata (LLVM_PROFDATA, else
# what scripts/find-llvm-profdata.sh finds for $(CXX): the first of the one it
# names, llvm-profdata-<clang major> and an unversioned llvm-profdata that
# reports that LLVM major, one of another major skipped). GCC reads
# its .gcda files from the directory directly and
# keeps -fprofile-correction (a GCC-only flag; clang ignores it with a warning,
# so it is not passed to clang).
ifneq ($(IS_ARM),)
    PGO_ARCH ?= arm64
else
    PGO_ARCH ?=
endif
PGO_PROFILE_DIR ?= pgo_profiles

# Output names: bare for the default build (x86 multi-tier, or arm64);
# arch-suffixed otherwise, so per-arch outputs don't collide.
ifeq ($(filter-out arm64,$(PGO_ARCH)),)
    PGO_INSTR_EXE = bwa-mem3.pgo-instr
    PGO_FINAL_EXE = bwa-mem3.pgo
else
    PGO_INSTR_EXE = bwa-mem3.pgo-instr.$(PGO_ARCH)
    PGO_FINAL_EXE = bwa-mem3.pgo.$(PGO_ARCH)
endif
# The inner make: the multi-tier link (as `single` does) or one arch=.
ifeq ($(PGO_ARCH),)
    PGO_SUBMAKE_ARGS = arch=$(BASELINE_ARCH) KERNEL_TIER_OBJS_LINK="$(KERNEL_TIER_OBJS)"
    PGO_SUBMAKE_GOAL = all-single
else
    PGO_SUBMAKE_ARGS = arch=$(PGO_ARCH)
    PGO_SUBMAKE_GOAL = all
endif
# Recursive (=), so the compiler is only probed when a pgo-use recipe expands it.
PGO_CXX_IS_CLANG = $(if $(findstring clang,$(shell $(CXX) --version 2>/dev/null | head -1)),1)
PGO_USE_FLAGS = $(if $(PGO_CXX_IS_CLANG),-fprofile-use=$(PGO_PROFILE_DIR)/default.profdata,-fprofile-use=$(PGO_PROFILE_DIR) -fprofile-correction)
LLVM_PROFDATA ?=
# Shell snippet: set $pd to a usable llvm-profdata or fail. The lookup is
# scripts/find-llvm-profdata.sh, which scripts/pgo-train.sh uses too.
PGO_FIND_PROFDATA = pd=$$(LLVM_PROFDATA='$(LLVM_PROFDATA)' bash scripts/find-llvm-profdata.sh '$(CXX)')
# $(call PGO_CHECK_PROFILE_DIR,<target>,<path>): fail when PGO_PROFILE_DIR is
# empty (its files would be /*.profraw and /default.profdata) or <path> holds
# whitespace.
PGO_CHECK_PROFILE_DIR = $(if $(strip $(PGO_PROFILE_DIR)),,$(error $(1): PGO_PROFILE_DIR is empty; set it to the raw-profile directory (default pgo_profiles)))$(if $(word 2,$(2)),$(error $(1): PGO_PROFILE_DIR '$(PGO_PROFILE_DIR)' ($(2)) holds whitespace, which the compile lines cannot carry; set PGO_PROFILE_DIR to an absolute path without spaces))

pgo-generate:
	$(call PGO_CHECK_PROFILE_DIR,pgo-generate,$(abspath $(PGO_PROFILE_DIR)))
	rm -f src/*.o $(BWA_LIB) $(PGO_PROFILE_DIR)/*.profraw $(PGO_PROFILE_DIR)/default.profdata
	$(MAKE) $(PGO_SUBMAKE_ARGS) EXE=$(PGO_INSTR_EXE) BWA_PGO_MODE=off EXTRA_CXXFLAGS="$(EXTRA_CXXFLAGS)" PGO_SUBMAKE_CXXFLAGS="-fprofile-generate=$(abspath $(PGO_PROFILE_DIR))" CXX="$(CXX)" USE_MPI=0 $(PGO_SUBMAKE_GOAL)
	@echo "PGO instrumented binary built: $(PGO_INSTR_EXE) ($(or $(PGO_ARCH),multi-tier), profile dir=$(PGO_PROFILE_DIR))"
	@echo "Run training workload with $(PGO_INSTR_EXE), then: make pgo-use$(if $(PGO_ARCH), PGO_ARCH=$(PGO_ARCH)) PGO_PROFILE_DIR=$(PGO_PROFILE_DIR)"

# pgo-merge: pgo-use's first step, on its own so that a missing profile or
# llvm-profdata fails before pgo-use removes any object. llvm-profdata is
# looked up only when there are raw profiles to merge (a merged
# default.profdata alone needs none). The merge writes a temporary file, which
# replaces default.profdata only when the merge succeeds and writes a nonempty
# profile, so a failed merge leaves the previous one as it was.
pgo-merge:
	$(call PGO_CHECK_PROFILE_DIR,pgo-merge,$(PGO_PROFILE_DIR))
	@set -e; if [ "$(PGO_CXX_IS_CLANG)" = 1 ]; then \
	if ls $(PGO_PROFILE_DIR)/*.profraw >/dev/null 2>&1; then \
	    $(PGO_FIND_PROFDATA); tmp=$(PGO_PROFILE_DIR)/default.profdata.tmp.$$$$; rm -f "$$tmp"; \
	    echo "$$pd merge -o $(PGO_PROFILE_DIR)/default.profdata $(PGO_PROFILE_DIR)/*.profraw"; \
	    if ! "$$pd" merge -o "$$tmp" $(PGO_PROFILE_DIR)/*.profraw || [ ! -s "$$tmp" ]; then \
	        rm -f "$$tmp"; \
	        echo "pgo-use: $$pd merge failed or wrote no profile; $(PGO_PROFILE_DIR)/default.profdata is unchanged" >&2; exit 1; \
	    fi; \
	    mv -f "$$tmp" $(PGO_PROFILE_DIR)/default.profdata; \
	elif [ ! -s $(PGO_PROFILE_DIR)/default.profdata ]; then \
	    echo "pgo-use: no $(PGO_PROFILE_DIR)/*.profraw or default.profdata; run make pgo-generate and a training workload first" >&2; exit 1; \
	fi; fi

# The inner make builds without the committed profile (BWA_PGO_MODE=off), so
# pgo-use names its own: `bwa-mem3 version` prints `PGO: custom`.
pgo-use: pgo-merge
	rm -f src/*.o $(BWA_LIB)
	$(MAKE) $(PGO_SUBMAKE_ARGS) EXE=$(PGO_FINAL_EXE) BWA_PGO_MODE=off PGO_ID_CXXFLAGS="-DBWA3_PGO_ID='\"custom\"'" EXTRA_CXXFLAGS="$(EXTRA_CXXFLAGS)" PGO_SUBMAKE_CXXFLAGS="$(PGO_USE_FLAGS)" CXX="$(CXX)" USE_MPI=0 $(PGO_SUBMAKE_GOAL)
	@echo "PGO optimized binary built: $(PGO_FINAL_EXE) ($(or $(PGO_ARCH),multi-tier))"

# Staleness check for the committed profile (release time, or after a refresh):
# rebuild the default binary with the committed profile and PGO_WARN=1, list
# every function whose profile clang dropped because its control flow changed
# since training (templates and inline functions included), and fail if there
# are more than PGO_STALE_MAX (default 0). A fresh profile from
# scripts/pgo-train.sh at the release commit has none. It also lists, without
# failing on them, the functions with no profile at all: code added or renamed
# since training, which a stale-function count cannot see (the x86 unsuffixed
# kernel objects, which the binary does not link, show up there too). The log
# is left in pgo-check.log, which scripts/pgo-check-log.sh reads; a dry run
# (make -n) builds nothing and leaves it alone.
PGO_STALE_MAX ?= 0
pgo-check:
	@case '$(PGO_STALE_MAX)' in ''|*[!0-9]*) echo "pgo-check: PGO_STALE_MAX must be a non-negative integer (got '$(PGO_STALE_MAX)')" >&2; exit 2;; esac
	@if [ "$(BWA_PGO_MODE)" != on ]; then echo "pgo-check: PGO resolves to off for this toolchain; run with PGO=on to see why" >&2; exit 1; fi
ifeq ($(DRY_RUN),)
	rm -f src/*.o $(BWA_LIB)
	@rc=0; $(MAKE) PGO_WARN=1 USE_MPI=0 $(DEFAULT_BUILD_GOAL) > pgo-check.log 2>&1 || rc=$$?; \
	if [ $$rc -ne 0 ]; then tail -n 40 pgo-check.log; echo "pgo-check: the build failed (rc $$rc); see pgo-check.log" >&2; exit $$rc; fi
endif
	@bash scripts/pgo-check-log.sh pgo-check.log '$(PGO_STALE_MAX)' '$(BWA_PGO_PROFILE) ($(BWA_PGO_ID))'

# pgo-clean removes PGO_PROFILE_DIR with rm -rf (GCC writes its .gcda files in
# subdirectories), so it refuses a directory that is empty, /, the committed
# profiles' PGO_DIR, or this checkout or one that holds it (., .., ...). The
# shell compares the real paths, quoted, so a symlink to one of those is
# refused too and a checkout path with a space is not split. Each is resolved
# with cd -P, which follows a link before a `..` after it, as rm does (a plain
# cd drops `link/..` textually and could approve another directory).
PGO_SQ = $(subst ','\'',$(1))
pgo-clean:
	@d='$(call PGO_SQ,$(PGO_PROFILE_DIR))'; keep='$(call PGO_SQ,$(PGO_DIR))'; here=$$(pwd -P); bad=; \
	if [ -z "$$d" ]; then bad=1; \
	elif [ -e "$$d" ] || [ -L "$$d" ]; then \
	    r=$$(cd -P "$$d" 2>/dev/null && pwd -P) || r=; \
	    k=$$(cd -P "$$keep" 2>/dev/null && pwd -P) || k=; \
	    if [ -z "$$r" ] || [ "$$r" = / ] || [ "$$r" = "$$k" ]; then bad=1; fi; \
	    case "$$here/" in "$$r"/*) bad=1;; esac; \
	fi; \
	if [ -n "$$bad" ]; then echo "pgo-clean: refusing to remove PGO_PROFILE_DIR='$$d' (empty, not a directory, /, PGO_DIR, or this checkout or a directory holding it)" >&2; exit 1; fi; \
	echo "rm -rf '$$d' bwa-mem3.pgo-instr bwa-mem3.pgo bwa-mem3.pgo-instr.* bwa-mem3.pgo.* pgo-check.log"; \
	rm -rf "$$d" bwa-mem3.pgo-instr bwa-mem3.pgo bwa-mem3.pgo-instr.* bwa-mem3.pgo.* pgo-check.log

# profile-build / lto-build target arch: arm64 on Apple Silicon / aarch64
# hosts (preserves prior behavior), and native otherwise (unlike PGO_ARCH,
# which is empty on x86: the multi-tier build). Override at the command line for cross-builds, e.g.
#   make profile-build PROFILE_ARCH=avx2
#   make lto-build LTO_ARCH=avx512bw
ifneq ($(IS_ARM),)
    PROFILE_ARCH ?= arm64
    LTO_ARCH     ?= arm64
else
    PROFILE_ARCH ?= native
    LTO_ARCH     ?= native
endif

# Compute-only profile build. -DDISABLE_OUTPUT short-circuits BAM/SAM
# per-record writes AND writer open + header emit, so wall-clock measurements
# exclude all output I/O (no -o file open, no @HD/@SQ/@PG emission). All
# upstream alignment work runs unchanged; the per-stage tprof[] counters
# (printed at end of run) are unaffected. It builds without the committed PGO
# profile, which was trained on the default build, not on this one.
# Usage: make profile-build
#        make profile-build PROFILE_ARCH=avx2     # cross-build
#        ./bwa-mem3.profile mem -t N idx r1.fq.gz r2.fq.gz
profile-build:
	rm -f src/*.o $(BWA_LIB)
	$(MAKE) arch=$(PROFILE_ARCH) EXE=bwa-mem3.profile BWA_PGO_MODE=off EXTRA_CXXFLAGS="$(EXTRA_CXXFLAGS) -DDISABLE_OUTPUT" CXX="$(CXX)" USE_MPI=0 all
	@echo "Compute-only profile binary: bwa-mem3.profile (arch=$(PROFILE_ARCH), output I/O skipped)"
	# Drop variant-flagged objects from the shared cache so a subsequent
	# `make all` doesn't relink stale -DDISABLE_OUTPUT objects.
	rm -f src/*.o $(BWA_LIB)

profile-clean:
	rm -f bwa-mem3.profile

# Separate Link-Time Optimization build (bwa-mem3.lto). The default build
# already links with LTO where the toolchain supports it (see LTO above);
# this target predates that and is kept for GCC LTO and single-ISA cross-builds.
# It passes its own -flto, so it turns the default LTO off for its inner make,
# and the committed PGO profile too, so it measures LTO alone.
# Usage: make lto-build
#        make lto-build LTO_ARCH=avx2             # cross-build
#        ./bwa-mem3.lto mem -t N idx r1.fq.gz r2.fq.gz
# Compiles all bwa-mem3 sources with LTO and links with LTO. Non-bwa-mem3
# deps (htslib, mimalloc) keep their non-LTO objects; the
# linker still does LTO across bwa-mem3's own .o. On GCC,
# -fno-semantic-interposition additionally allows more aggressive inlining
# across translation units (no effect on clang, silently ignored).

# LTO_FLAG is detected at recipe-time (not Makefile-parse time) so a stale
# or missing $(CXX) doesn't print a "command not found" warning on every
# `make` invocation that doesn't even target lto-build.
lto-build:
	rm -f src/*.o $(BWA_LIB)
	# GCC + Docker BuildKit jobserver workaround (fg-labs/bwa-mem3#121).
	#
	# Symptom: under BuildKit `make lto-build` dies with
	#   make[2]: *** write jobserver: Bad file descriptor.  Stop.
	#   lto-wrapper: fatal error: make returned 2 exit status
	# linux/arm64 happens to dodge it; linux/amd64 reproduces every time.
	#
	# Root cause: GNU make 4.3's jobserver uses a pair of pipe FDs the parent
	# make advertises in MAKEFLAGS. The chain that breaks under BuildKit is
	# `make[1]` → `gcc -flto` → `lto-wrapper` → `make[2]`. GCC's hygienic
	# subprocess infrastructure sets FD_CLOEXEC on inherited file descriptors
	# it doesn't recognize as compiler-relevant, which closes the jobserver
	# FDs before lto-wrapper's `make[2]` can see them. `make[2]` reads
	# MAKEFLAGS, finds the FD numbers, tries to write to them, and dies on
	# EBADF. This is a known GNU make 4.3 limitation;
	# `--jobserver-style=fifo` (GNU make 4.4+) would survive the chain by
	# using a named FIFO instead of FDs, but Debian Bookworm — and therefore
	# the benchmark suite's Docker base image — ships make 4.3.
	#
	# Tried and rejected:
	#   - `-flto=auto`: still attempts jobserver negotiation on GCC 12.
	#   - `-flto=N` alone: lto-wrapper still spawns a sub-make that inherits
	#     MAKEFLAGS via the GCC env.
	#   - Clearing MAKEFLAGS for the recursive make `+` `-j$N`: the recursive
	#     make freshly opens its own jobserver FDs in its process, but those
	#     FDs still get CLOEXEC'd by GCC during the LTO link step, so
	#     lto-wrapper's make[2] still hits EBADF.
	#
	# Fix that works: drive the recursive make with `-j1` so it does NOT
	# advertise a jobserver in MAKEFLAGS at all. With nothing advertised,
	# lto-wrapper's make[2] doesn't try to inherit one — it uses the
	# parallelism level requested by `-flto=$$LTO_JOBS` directly, via its
	# own freshly-opened FDs scoped to the lto-wrapper process tree. The
	# inner compile phase goes serial (~5 min cost on a bench-fleet build);
	# the LTO link phase, which dominates LTO build time, stays parallel.
	# Acceptable trade-off for a per-SHA one-shot build.
	#
	# When BuildKit is not in the picture (local dev, traditional CI) the
	# -j1 inner compile is the same single-fork-per-recipe-line behavior
	# `make all -j1` would have produced — no behavioral regression vs.
	# running `make lto-build` without -j on the outer level. The fix only
	# changes the parallelism breakdown, not the build product.
	#
	# Clang's `-flto=thin` branch is unaffected — ThinLTO uses its own
	# parallelism, not the GNU make jobserver, and never participated in
	# the FD inheritance dance.
	@CXX_VERSION="$$($(CXX) --version 2>&1 | head -1)"; \
	  LTO_JOBS=$$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 1); \
	  case "$$CXX_VERSION" in *clang*) LTO_FLAG=-flto=thin ;; *) LTO_FLAG=-flto=$$LTO_JOBS ;; esac; \
	  echo "LTO_FLAG=$$LTO_FLAG (cxx: $$CXX_VERSION, arch: $(LTO_ARCH), lto-jobs: $$LTO_JOBS)"; \
	  MAKEFLAGS= MAKEOVERRIDES= \
	    $(MAKE) -j1 arch=$(LTO_ARCH) EXE=bwa-mem3.lto BWA_LTO_MODE=off BWA_PGO_MODE=off EXTRA_CXXFLAGS="$(EXTRA_CXXFLAGS) $$LTO_FLAG -fno-semantic-interposition" EXTRA_CFLAGS="$(EXTRA_CFLAGS)" CXX="$(CXX)" USE_MPI=0 all
	@echo "LTO binary: bwa-mem3.lto (arch=$(LTO_ARCH))"
	# Drop variant-flagged objects from the shared cache so a subsequent
	# `make all` doesn't relink stale -flto / -fno-semantic-interposition
	# objects.
	rm -f src/*.o $(BWA_LIB)

lto-clean:
	rm -f bwa-mem3.lto

# Print the effective mimalloc setting. Used by CI and humans.
print-mimalloc-config:
	@echo "USE_MIMALLOC=$(USE_MIMALLOC)"

# Print any variable's expanded value: `make print-OBJS`. Used by
# test/regression/make_header_deps.sh to enumerate the objects that must carry
# generated header dependencies, so that check covers whatever the lists hold
# today rather than a copy of them.
print-%:
	@echo '$($*)'

# Header dependencies, generated by $(DEPFLAGS) on every compile (see its
# definition above): one .d per object, alongside it, listing the headers that TU
# included. Globbed rather than derived from an object list so per-tier
# (src/%.avx2.o), native and standalone-test objects are all picked up.
# `-include` (not `include`) makes a glob that matches nothing — a clean tree —
# silently fine rather than a hard error.
-include src/*.d test/*.d $(LIBSAIS_OBJS:.o=.d)
