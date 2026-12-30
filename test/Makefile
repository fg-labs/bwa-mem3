##*****************************************************************************
##  bwa-mem3 test build
##
##  This Makefile produces:
##    - test/framework/libbwa_test_framework.a    (shared test-helper lib)
##    - test/bwa_mem3_tests_unit                  (doctest unit binary)
##    - test/bwa_mem3_tests_integration           (doctest integration binary)
##    - test/fmi_test, smem2_test, ...            (legacy per-binary tests,
##                                                  migrated one-by-one in
##                                                  follow-up PRs)
##
##  Arch flags (CXX, CXXFLAGS, CPPFLAGS, INCLUDES, LIBS) inherit from the
##  parent Makefile when invoked via `make -C test`. Override on the command
##  line for local builds that don't go through the parent (e.g. macOS ARM
##  direct builds — see the ARM branch below).
##*****************************************************************************

EXE = fmi_test smem2_test bwt_seed_strategy_test sa2ref_test xeonbsw bandedswa_zdrop_eweight_test smem_lockstep_parity_test bwtseed_lockstep_parity_test backwardext_konly_parity_test sa_lookup_sentinel_parity_test backwardext_parity_test seed_jump_table_test sa_resolve_parity_test header_insert_test packed_text_test system_test

# Doctest binaries — rules populated in Task 14 (unit) and Task 15
# (integration). Listed separately from $(EXE) so `all` and
# `run_unit_tests.sh` keep working during the framework-scaffolding PR.
DOCTEST_BINS = bwa_mem3_tests_unit bwa_mem3_tests_integration

UNAME_M := $(shell uname -m)
UNAME_S := $(shell uname -s)
IS_ARM  := $(filter $(UNAME_M),arm64 aarch64)

ifneq ($(IS_ARM),)
    CXX ?= clang++
    ifeq ($(UNAME_S),Darwin)
        # ?= keeps an override, := pins the value so brew runs once; see the
        # LIBDEFLATE_PREFIX note in the top-level Makefile.
        LIBOMP_PREFIX ?= $(shell brew --prefix libomp 2>/dev/null)
        LIBOMP_PREFIX := $(LIBOMP_PREFIX)
        ifeq ($(strip $(LIBOMP_PREFIX)),)
            $(error libomp not found: install with `brew install libomp`, or set LIBOMP_PREFIX to its install prefix)
        endif
        CXXFLAGS ?= -std=c++11 -O2 -Xpreprocessor -fopenmp -I$(LIBOMP_PREFIX)/include
        LIBS     ?= -L.. -L$(LIBOMP_PREFIX)/lib -lomp -lbwa ../ext/libsais/src/libsais.o ../ext/libsais/src/libsais64.o -lz -framework Accelerate ../ext/htslib/libhts.a -lpthread
    else
        CXXFLAGS ?= -std=c++11 -O2 -fopenmp
        LIBS     ?= -L.. -fopenmp -lbwa ../ext/libsais/src/libsais.o ../ext/libsais/src/libsais64.o -lz ../ext/htslib/libhts.a -lpthread
    endif
else
    CXX      ?= g++
    CXXFLAGS ?= -std=c++11 -fopenmp -mtune=native -march=native
    LIBS     ?= -L.. -fopenmp -lbwa ../ext/libsais/src/libsais.o ../ext/libsais/src/libsais64.o -lz ../ext/htslib/libhts.a -lpthread
endif

# Inherit htslib's transitive deps so libhts.a's libdeflate (and any other
# configure-autodetected feature) symbols resolve at link time. Two paths feed
# these in, and both must work because CI links this binary both ways:
#
#   - Via the parent's `test-binaries` recipe, which passes HTSLIB_static_LIBS /
#     HTSLIB_static_LDFLAGS as command-line overrides. A command-line
#     assignment wins over the definitions below, so that path is unchanged.
#   - Standalone (e.g. `cd test && make` from test/run_unit_tests.sh, or a bare
#     `make` that relinks a stale unit binary after the parent rebuilt
#     libbwa.a). Here no override is passed, so we pull the same generated
#     htslib_static.mk the parent uses. Without this, a standalone relink drops
#     -ldeflate/-lz/-lm and fails on htslib's unresolved libdeflate_* symbols.
#
# htslib_static.mk is generated when the parent builds libhts.a. It is read when
# a link line is expanded, not by an -include at parse time: a standalone `make
# -C test` can rebuild libhts.a, and with it this file, in the libsais-objs
# sub-make below, after this Makefile was parsed, and the link must take
# htslib's dependencies from the same build as the archive. The format is the
# one htslib's own rule writes (`NAME = value`). A missing file (a never-built
# tree) reads as empty, as the -include did.
HTSLIB_STATIC_MK      := ../ext/htslib/htslib_static.mk
HTSLIB_static_LIBS     = $(shell sed -n 's/^HTSLIB_static_LIBS = //p' $(HTSLIB_STATIC_MK) 2>/dev/null)
HTSLIB_static_LDFLAGS  = $(shell sed -n 's/^HTSLIB_static_LDFLAGS = //p' $(HTSLIB_STATIC_MK) 2>/dev/null)
LIBS    += $(HTSLIB_static_LIBS)
LDFLAGS += $(HTSLIB_static_LDFLAGS)

# The default FASTQ reader in libbwa.a (src/fast_reader.c, reached through
# bseq_read_fast and fr_fastq_next) inflates plain gzip with zlib-ng's native
# zng_* API and decodes BGZF blocks with libdeflate. Link both, resolved as the
# parent Makefile resolves them, so a test can call the reader: the vendored
# static zlib-ng archive by default (built before libbwa.a, whose
# src/fast_reader.o depends on it), a host zlib-ng with ZLIBNG_USE_VENDORED=0,
# and libdeflate from Homebrew on macOS. On Linux htslib's static deps usually
# carry -ldeflate already; naming it again is harmless. Each library comes
# after -lbwa in $(LIBS), as a static link needs. A ZLIBNG_USE_VENDORED given
# to the parent's command line reaches this sub-make; a standalone `make -C
# test` must be given the value libbwa.a was built with.
ZLIBNG_USE_VENDORED ?= 1
ifeq ($(ZLIBNG_USE_VENDORED),1)
    LIBS += ../ext/zlib-ng/build/libz-ng.a
else ifeq ($(UNAME_S),Darwin)
    ZLIBNG_PREFIX ?= $(shell brew --prefix zlib-ng 2>/dev/null)
    ZLIBNG_PREFIX := $(ZLIBNG_PREFIX)
    LIBS += -L$(ZLIBNG_PREFIX)/lib -lz-ng
else
    LIBS += -lz-ng
endif
ifeq ($(UNAME_S),Darwin)
    LIBDEFLATE_PREFIX ?= $(shell brew --prefix libdeflate 2>/dev/null)
    LIBDEFLATE_PREFIX := $(LIBDEFLATE_PREFIX)
    LIBS += -L$(LIBDEFLATE_PREFIX)/lib -ldeflate
else
    LIBS += -ldeflate
endif

ifneq ($(IS_ARM),)
    # Keep the ARM cache-line alignment in lock-step with the top-level Makefile:
    # CACHE_LINE_BYTES feeds _mm_malloc, so a build overriding
    # ARM_CACHE_LINE=64 (Neoverse/Graviton) must exercise the same allocation
    # configuration here as in the shipped libbwa.a objects. Command-line and
    # environment overrides win over this default; the top-level test-binaries
    # recipe also forwards it explicitly.
    ARM_CACHE_LINE ?= 128
    # Keep the ARM_CACHE_LINE validation in lock-step with the top-level Makefile:
    # CACHE_LINE_BYTES must be exactly one supported value, or _mm_malloc's
    # posix_memalign fails. Guard the token count first ($(filter) matches per
    # word, so "64 128" would slip past a bare membership test; this also rejects
    # empty), then the value itself with the supported values as the $(filter)
    # pattern (a user value used as the pattern could carry a `%` wildcard that
    # matches everything).
    ifneq ($(words $(ARM_CACHE_LINE)),1)
        $(error ARM_CACHE_LINE must be a single value, 64 or 128 (got '$(ARM_CACHE_LINE)'))
    endif
    ifeq ($(filter 64 128,$(ARM_CACHE_LINE)),)
        $(error ARM_CACHE_LINE must be 64 or 128 (got '$(ARM_CACHE_LINE)'))
    endif
    CPPFLAGS = -DENABLE_PREFETCH -D__SSE__=1 -D__SSE2__=1 -D__SSE3__=1 -D__SSSE3__=1 -D__SSE4_1__=1 -D__SSE4_2__=1 -DAPPLE_SILICON=1 -DCACHE_LINE_BYTES=$(ARM_CACHE_LINE)
    # Match the top-level Makefile's ARM_CPU / ARM_TUNE tuning so the test
    # binaries are built with the same -mcpu / -mtune as the shipped objects
    # (forwarded by the test-binaries recipe). The ARM_TUNE default mirrors the
    # top-level one for a standalone `make -C test`: neoverse-v2 on Linux, the
    # compiler default on macOS. As there, the default is dropped, with a note,
    # if $(CXX) rejects it (the only compiler this Makefile invokes); an explicit
    # or forwarded ARM_TUNE is passed through unchecked.
    ifneq ($(UNAME_S),Darwin)
        ARM_TUNE ?= neoverse-v2
        ifeq ($(origin ARM_TUNE),file)
            ARM_TUNE_OK := $(shell $(CXX) -mtune=$(ARM_TUNE) -x c++ -fsyntax-only /dev/null >/dev/null 2>&1 && echo ok)
            ifeq ($(ARM_TUNE_OK),)
                $(info NOTE: $(CXX) does not accept -mtune=$(ARM_TUNE); building the tests with the compiler's default tuning.)
                ARM_TUNE :=
            endif
        endif
    endif
    ifneq ($(ARM_CPU),)
        CPPFLAGS += -mcpu=$(ARM_CPU)
    else ifneq ($(ARM_TUNE),)
        CPPFLAGS += -mtune=$(ARM_TUNE)
    endif
    INCLUDES = -I../src -I../ext/sse2neon -I../ext -I../ext/htslib
else
    CPPFLAGS = -DENABLE_PREFETCH
    INCLUDES = -I../src -I../ext -I../ext/htslib
endif

FRAMEWORK_DIR   := framework
INTEGRATION_DIR := integration
UNIT_DIR        := unit

# ARCH_FLAGS_FROM_PARENT: propagated from the parent Makefile's
# `test-binaries` target so the test build sees the same __AVX2__ /
# __AVX512BW__ / APPLE_SILICON macros as libbwa.a. Required for the
# BWA_TESTS_HAVE_KSWV macro in kswv_runner.h to evaluate consistently
# between libbwa.a and the test binary.
#
# IMPORTANT: we also strip -march=native / -mtune=native from the
# default CXXFLAGS. Those flags enable every feature the runner CPU
# supports (so e.g. an AVX2-capable runner silently defines __AVX2__
# even on the `sse41` matrix row) and GCC only has -mno-<feat> to
# disable, not -m<arch-only>. Stripping + re-adding the parent's
# arch flags gives the test build the same ISA surface libbwa.a saw.
ifneq ($(ARCH_FLAGS_FROM_PARENT),)
    CXXFLAGS := $(filter-out -march=native -mtune=native,$(CXXFLAGS)) $(ARCH_FLAGS_FROM_PARENT)
endif

# EXTRA_CXXFLAGS: the parent's extra C++ flags (`make EXTRA_CXXFLAGS=...` on the
# parent's command line reaches this sub-make through MAKEFLAGS). The test
# objects take them too, so a macro that changes a header-inline function (the
# BWA_MEM3_DEBUG_* checks in ungapped_ext.h and FMI_search.h, say) is compiled
# the same way here as in libbwa.a: the unit cases that call such a function
# directly run its checks, and the link sees one definition of it, not two.
CXXFLAGS += $(EXTRA_CXXFLAGS)

# COVERAGE=1 augments CXXFLAGS/LDFLAGS with --coverage and overrides -O2 with
# $(COVERAGE_OPT): -O0 by default, so gcov line numbers correspond 1:1 with
# source; the CI `coverage` job sets -O1. Matches the parent Makefile's coverage
# plumbing (see COVERAGE_OPT there for the -O1 trade-off).
COVERAGE_OPT ?= -O0
ifneq ($(COVERAGE),)
    CXXFLAGS += $(COVERAGE_OPT) --coverage
    LDFLAGS  += --coverage
endif
# ASAN=1 builds the test objects and links the binaries with AddressSanitizer,
# to match a libbwa.a built with the parent's ASAN=1 (an instrumented library
# needs the runtime at link). LeakSanitizer comes with it on Linux.
ifneq ($(strip $(ASAN)),)
    CXXFLAGS += -fsanitize=address -fno-omit-frame-pointer
    LDFLAGS  += -fsanitize=address
endif
FRAMEWORK_SRCS := $(FRAMEWORK_DIR)/scoring.cpp \
                  $(FRAMEWORK_DIR)/meth_scoring.cpp \
                  $(FRAMEWORK_DIR)/seqpair_gen.cpp \
                  $(FRAMEWORK_DIR)/seqpair_batch.cpp \
                  $(FRAMEWORK_DIR)/ksw_runner.cpp \
                  $(FRAMEWORK_DIR)/kswv_runner.cpp \
                  $(FRAMEWORK_DIR)/kswr_cmp.cpp \
                  $(FRAMEWORK_DIR)/junit_reporter.cpp \
                  $(FRAMEWORK_DIR)/test_main.cpp
FRAMEWORK_OBJS := $(FRAMEWORK_SRCS:.cpp=.o)
FRAMEWORK_LIB  := $(FRAMEWORK_DIR)/libbwa_test_framework.a

FRAMEWORK_INCLUDES := $(INCLUDES) -I$(FRAMEWORK_DIR)

# Legacy integration-binary sources live under integration/ after the
# Task 11 migration. We still emit their binaries at test/<name> so that
# run_unit_tests.sh and the proto-neon-kswv.yml workflow keep working.
# No `vpath` is needed: every legacy target spells out its source as
# $(INTEGRATION_DIR)/<name>.o, satisfied by the explicit pattern rule
# further down.

.PHONY: all framework unit integration tools clean libsais-objs
.SUFFIXES: .cpp .o

# Default: build everything.
all: framework unit integration tools $(EXE)

# -- Framework static lib ----------------------------------------------------

framework: $(FRAMEWORK_LIB)

$(FRAMEWORK_LIB): $(FRAMEWORK_OBJS)
	ar rcs $@ $^

$(FRAMEWORK_DIR)/%.o: $(FRAMEWORK_DIR)/%.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(FRAMEWORK_INCLUDES) -MMD -MP $< -o $@

# -- Fixture tools ------------------------------------------------------------

# tools/mem_synth_ref.c regenerates test/fixtures/mem_synth.fa and, with --check,
# verifies the committed copy (`make test` runs the check). Plain C99 with no
# libbwa dependency, so it builds with the host's cc on every row.
MEM_SYNTH_REF := mem_synth_ref

tools: $(MEM_SYNTH_REF)

$(MEM_SYNTH_REF): tools/mem_synth_ref.c
	$(CC) -std=c99 -O2 -Wall -Wextra -o $@ $<

# -- Doctest unit/integration binaries (populated in Task 12 + 13) ---------

UNIT_SRCS := $(wildcard $(UNIT_DIR)/test_*.cpp)
UNIT_OBJS := $(UNIT_SRCS:.cpp=.o)
UNIT_BIN  := bwa_mem3_tests_unit

# Fail fast if no test_*.cpp files are present in unit/. The link line
# would otherwise pull only test_main.o out of the framework lib and
# silently produce a binary with zero TEST_CASEs that reports "no
# assertions" as a green CI run.
#
# Gate the check on the active goals so `make clean` (and other
# non-build targets) still works on a checkout with no unit tests yet.
# `$(error ...)` is evaluated at parse time, regardless of the requested
# goal, so without the MAKECMDGOALS filter every invocation would abort.
ifeq ($(strip $(UNIT_SRCS)),)
  ifneq ($(filter unit all,$(or $(MAKECMDGOALS),all)),)
    $(error No test_*.cpp sources found in $(UNIT_DIR)/. Add a unit test or pick a different target (e.g. `make -C test clean`).)
  endif
endif

unit: $(UNIT_BIN)

# aarch64: the unit binary also links the parent's src/bandedSWA.rowalt.o (see
# BSW8_ROW_LEAN in src/bandedSWA.cpp). The parent's test-binaries target builds
# it first, with libbwa.a's compile line. A standalone `make -C test` asks for it
# in the libsais-objs sub-make (two concurrent parent makes would race on the
# parent's .build-flags.tmp), which rebuilds it only when it is missing or a
# source or header changed, then with that sub-make's flags. The binary relinks
# only if the object changed.
ifneq ($(IS_ARM),)
UNIT_EXTRA_OBJS := ../src/bandedSWA.rowalt.o
PARENT_EXTRA_OBJS := src/bandedSWA.rowalt.o
../src/bandedSWA.rowalt.o: libsais-objs
	@:
endif

$(UNIT_BIN): $(UNIT_OBJS) $(UNIT_EXTRA_OBJS) $(FRAMEWORK_LIB) ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(UNIT_OBJS) $(UNIT_EXTRA_OBJS) $(FRAMEWORK_LIB) $(LIBS)

$(UNIT_DIR)/%.o: $(UNIT_DIR)/%.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(FRAMEWORK_INCLUDES) -MMD -MP $< -o $@

INTEGRATION_TEST_SRCS := $(wildcard $(INTEGRATION_DIR)/test_*.cpp) \
                         $(wildcard $(INTEGRATION_DIR)/placeholder.cpp)
INTEGRATION_TEST_OBJS := $(INTEGRATION_TEST_SRCS:.cpp=.o)
INTEGRATION_BIN       := bwa_mem3_tests_integration

integration: $(INTEGRATION_BIN)

$(INTEGRATION_BIN): $(INTEGRATION_TEST_OBJS) $(FRAMEWORK_LIB) ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(INTEGRATION_TEST_OBJS) $(FRAMEWORK_LIB) $(LIBS)

# Integration tests use the framework headers; override the generic
# integration/%.o rule added in Task 12 for test_* / placeholder files.
$(INTEGRATION_DIR)/test_%.o: $(INTEGRATION_DIR)/test_%.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(FRAMEWORK_INCLUDES) -MMD -MP $< -o $@

$(INTEGRATION_DIR)/placeholder.o: $(INTEGRATION_DIR)/placeholder.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(FRAMEWORK_INCLUDES) -MMD -MP $< -o $@

# -- Legacy per-binary tests (sources under integration/; binaries emit in test/) -

.cpp.o:
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

# libsais object files live in the parent build tree and link into every
# test binary via $(LIBS) — they appear as bare paths inside the link
# command, NOT as make prerequisites, so make doesn't know to build them
# on demand. Delegate to the parent Makefile's LIBSAIS_OBJS rule
# (-DLIBSAIS_OPENMP / -O3 flag set stays in one place) and gate every test
# binary behind it via an order-only prerequisite — fires once per
# invocation without forcing the test binaries to relink. The parent's
# target paths are relative to its own dir, so we drop the leading `../`
# when invoking it.
#
# Cover both the legacy $(EXE) binaries AND the doctest unit/integration
# binaries: when libbwa.a is restored from a CI cache without a fresh
# parent `make` (e.g. proto-neon-kswv.yml's both-caches-hit path), $(BWA_LIB)
# is already up-to-date so the parent never triggers libsais.o on its own.
# On aarch64 the same sub-make also builds the unit binary's second bandedSWA
# copy (PARENT_EXTRA_OBJS, above).
#
# `-o .build-flags`: flag variables that came from the environment are passed
# on to this nested make with the values this Makefile gave them (an environment
# CPPFLAGS is replaced above), so its flag set can differ from the build that
# made libbwa.a. Holding the
# parent's flag stamp old keeps that difference from rewriting the stamp and
# recompiling these objects; they are still rebuilt when missing or when a
# source or header changed.
# The vendored zlib-ng archive is linked through $(LIBS) too, so it is asked
# for here as well: a libbwa.a restored from a cache does not bring it along.
ifeq ($(ZLIBNG_USE_VENDORED),1)
PARENT_EXTRA_OBJS += ext/zlib-ng/build/libz-ng.a
# A normal parent gate plus recipe makes make refresh the archive timestamp
# after the sub-make; an order-only gate caches the old timestamp on make 3.81.
# Consumers still relink only when the archive itself actually changed.
../ext/zlib-ng/build/libz-ng.a: libsais-objs
	@:
$(EXE) $(UNIT_BIN) $(INTEGRATION_BIN): ../ext/zlib-ng/build/libz-ng.a
endif

libsais-objs:
	$(MAKE) -C .. -o .build-flags ext/libsais/src/libsais.o ext/libsais/src/libsais64.o $(PARENT_EXTRA_OBJS)

$(EXE) $(UNIT_BIN) $(INTEGRATION_BIN): | libsais-objs

# libhts.a is linked by path through $(LIBS) as well, so a changed archive has to
# relink these even when libbwa.a did not change. The parent rebuilds it after an
# htslib bump: test-binaries depends on it, and a standalone `make -C test` asks
# for it in the libsais-objs sub-make. The gate is the same as zlib-ng's above,
# so an archive that sub-make rebuilt is stat'ed again in this invocation.
PARENT_EXTRA_OBJS += ext/htslib/libhts.a
../ext/htslib/libhts.a: libsais-objs
	@:
$(EXE) $(UNIT_BIN) $(INTEGRATION_BIN): ../ext/htslib/libhts.a

# Every standalone binary below also lists ../libbwa.a as a prerequisite so a
# library rebuild relinks it. Without that, `make <test>` after a src/ change
# said "up to date" and ran the OLD library -- a parity test can then pass or
# fail against code that is no longer in the tree. The archive is a
# prerequisite only (it is linked through $(LIBS) as -lbwa), hence the
# $(filter %.o,$^) on the link line.
# NB: $(LDFLAGS) is threaded through every link rule below so COVERAGE=1
# (which appends --coverage to LDFLAGS at the top of the file) propagates
# uniformly. Without it, `make -C test all COVERAGE=1` would leave the
# legacy binaries with unresolved __gcov_* symbols even though the .o
# files were compiled with --coverage. CI doesn't rebuild these targets
# under coverage, but local-dev `make all` did.
fmi_test: $(INTEGRATION_DIR)/fmi_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

smem2_test: $(INTEGRATION_DIR)/smem2_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

sa2ref_test: $(INTEGRATION_DIR)/sa2ref_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

bwt_seed_strategy_test: $(INTEGRATION_DIR)/bwt_seed_strategy_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

xeonbsw: $(INTEGRATION_DIR)/main_banded.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

bandedswa_zdrop_eweight_test: $(INTEGRATION_DIR)/bandedswa_zdrop_eweight_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

smem_lockstep_parity_test: smem_lockstep_parity_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

bwtseed_lockstep_parity_test: bwtseed_lockstep_parity_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

backwardext_konly_parity_test: backwardext_konly_parity_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

sa_lookup_sentinel_parity_test: sa_lookup_sentinel_parity_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

backwardext_parity_test: backwardext_parity_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

seed_jump_table_test: seed_jump_table_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

sa_resolve_parity_test: sa_resolve_parity_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

header_insert_test: header_insert_test.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

# Build test-local copies of packed_text.cpp / system.cpp into test/
# rather than ../src/. The parent build's CXXFLAGS (`-O3 -fpermissive`,
# `-DSAIS=1`, `-DLIBSAIS_OPENMP`) differ from this Makefile's
# (`-O2 -fopenmp -mtune=native -march=native`, `-DENABLE_PREFETCH`),
# and writing back into ../src/*.o would silently overwrite parent build
# artifacts with a different ABI/flag set — `ar rcs libbwa.a ...` would
# then archive the test-flagged objects on the next parent rebuild.
# They still link ../libbwa.a through $(LIBS) (packed_text.cpp calls
# err_fatal, which lives there), so they carry the same prerequisite as
# the rules above.
packed_text_test: packed_text_test.o packed_text_lib.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

packed_text_test.o: ../src/packed_text.h framework/temp_path.h
packed_text_lib.o: ../src/packed_text.cpp ../src/packed_text.h
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

system_test: system_test.o system_lib.o ../libbwa.a
	$(CXX) $(LDFLAGS) -o $@ $(filter %.o,$^) $(LIBS)

system_test.o: ../src/system.h ../src/libsais_build.h
system_lib.o: ../src/system.cpp ../src/system.h
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

$(INTEGRATION_DIR)/%.o: $(INTEGRATION_DIR)/%.cpp
	$(CXX) -c $(CXXFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

# `make -C test print-EXE` etc.: lets test/regression/make_test_relink.sh
# enumerate the standalone binaries from this file rather than from a copy
# of the list (same idiom as the parent Makefile's print-%).
print-%:
	@echo '$($*)'


# Coverage/sanitizer stamp for this directory's objects, rewritten only when its text
# changes (the parent's .build-flags trick): switching COVERAGE, COVERAGE_OPT or ASAN
# on an incremental build recompiles every test object instead of linking
# objects instrumented at the old level (or not at all) against a libbwa.a
# built at the new one. ZLIBNG_USE_VENDORED is keyed too: it picks which
# zlib-ng the unit binary links, and no object prerequisite changes when it
# flips, so without it a switched build would keep the old link. It is keyed
# on those knobs only, not on the whole flag text, because this directory is
# built both by the parent's test-binaries (with its arch flags) and
# standalone by test/run_unit_tests.sh (without them); a full-text key would
# rebuild every object between the two.
#
# Written at parse time rather than by a FORCE recipe, so the stamp is a plain
# file to make: a dry run (`make -n`, which test/regression/make_test_relink.sh
# relies on) would otherwise assume a FORCE'd stamp was remade and report every
# object and binary out of date. The value is four make flags (no quotes), and
# the write goes through a per-process temp file and mv, so concurrent makes
# cannot leave a torn stamp.
TEST_FLAGS_STAMP := .test-build-flags
TEST_FLAGS_SIG := COVERAGE=$(COVERAGE)|COVERAGE_OPT=$(if $(COVERAGE),$(COVERAGE_OPT))|ASAN=$(strip $(ASAN))|ZLIBNG_USE_VENDORED=$(ZLIBNG_USE_VENDORED)
ifneq ($(shell cat $(TEST_FLAGS_STAMP) 2>/dev/null),$(TEST_FLAGS_SIG))
    $(shell printf '%s\n' '$(TEST_FLAGS_SIG)' > $(TEST_FLAGS_STAMP).$$$$ && mv $(TEST_FLAGS_STAMP).$$$$ $(TEST_FLAGS_STAMP))
endif
$(TEST_FLAGS_STAMP): ;

$(FRAMEWORK_OBJS) $(UNIT_OBJS) $(INTEGRATION_TEST_OBJS) \
    $(patsubst %.cpp,%.o,$(wildcard $(INTEGRATION_DIR)/*.cpp) $(wildcard *.cpp)) \
    packed_text_lib.o system_lib.o: $(TEST_FLAGS_STAMP)

clean:
	rm -f $(TEST_FLAGS_STAMP) *.o *.d $(INTEGRATION_DIR)/*.o $(INTEGRATION_DIR)/*.d \
	      $(UNIT_DIR)/*.o $(UNIT_DIR)/*.d \
	      $(FRAMEWORK_OBJS) $(FRAMEWORK_DIR)/*.d $(FRAMEWORK_LIB) $(EXE) $(DOCTEST_BINS) \
	      $(MEM_SYNTH_REF)
	rm -f *.gcno *.gcda $(INTEGRATION_DIR)/*.gcno $(INTEGRATION_DIR)/*.gcda \
	      $(UNIT_DIR)/*.gcno $(UNIT_DIR)/*.gcda \
	      $(FRAMEWORK_DIR)/*.gcno $(FRAMEWORK_DIR)/*.gcda

# Pull in auto-generated header deps so editing a header triggers a
# rebuild of dependent .o files. Generated by -MMD -MP on each compile.
-include $(FRAMEWORK_OBJS:.o=.d) $(UNIT_OBJS:.o=.d) $(INTEGRATION_TEST_OBJS:.o=.d)

# Common header prerequisites shared by the FM-index / seeding integration and
# parity tests. Extracted to a single variable so each target keeps one
# dependency line (checkmake flags a target whose prerequisites are split across
# multiple rules) and the header set has one source of truth.
FMI_TEST_HEADERS := ../src/FMI_search.h ../src/bntseq.h ../src/read_index_ele.h \
                    ../src/bwa.h ../src/bwt.h ../src/utils.h ../src/macro.h

# DO NOT DELETE
integration/bwt_seed_strategy_test.o: $(FMI_TEST_HEADERS)
integration/fmi_test.o: $(FMI_TEST_HEADERS)
integration/main_banded.o: ../src/bandedSWA.h ../src/macro.h
integration/bandedswa_zdrop_eweight_test.o: ../src/bandedSWA.h ../src/bsw_compact.h ../src/macro.h framework/bsw_may_stop.h framework/ext_result.h
integration/sa2ref_test.o: $(FMI_TEST_HEADERS)
integration/smem2_test.o: $(FMI_TEST_HEADERS)
smem_lockstep_parity_test.o: $(FMI_TEST_HEADERS) ../src/smem_parked.h seed_jump_test_util.h lockstep_parity_test_util.h
bwtseed_lockstep_parity_test.o: $(FMI_TEST_HEADERS) seed_jump_test_util.h lockstep_parity_test_util.h
backwardext_konly_parity_test.o: $(FMI_TEST_HEADERS)
sa_lookup_sentinel_parity_test.o: $(FMI_TEST_HEADERS)
backwardext_parity_test.o: $(FMI_TEST_HEADERS) cp_file_oracle.h ../src/fm_index_writer.h
seed_jump_table_test.o: $(FMI_TEST_HEADERS) ../src/bwa_shm.h ../src/bwa_shm.cpp ../src/bwa_madvise.h ../src/fmi_seed_api.h seed_jump_test_util.h framework/temp_dir.h framework/temp_path.h framework/stderr_capture.h
sa_resolve_parity_test.o: $(FMI_TEST_HEADERS) cp_file_oracle.h ../src/fm_index_writer.h
header_insert_test.o: ../src/bwa.h framework/temp_path.h
