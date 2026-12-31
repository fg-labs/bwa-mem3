# Settings shared by the top-level Makefile and test/Makefile, which both include
# this file. A path relative to one Makefile's directory does not belong here.

# Host platform. macOS ("arm64") and Linux ("aarch64") are the same ARM target.
UNAME_M := $(shell uname -m)
UNAME_S := $(shell uname -s)
IS_ARM  := $(filter $(UNAME_M),arm64 aarch64)

# $(eval $(call SET_BREW_PREFIX,<variable>,<library>)) sets <variable> to the library's
# Homebrew prefix, in two steps so brew runs once per build: ?= keeps an
# environment or command-line override but is recursive, so on its own it reruns
# $(shell) at every reference; the := then pins the value, and the export hands it
# to the sub-makes, whose own ?= then keeps it.
define SET_BREW_PREFIX
$(1) ?= $$(shell brew --prefix $(2) 2>/dev/null)
export $(1) := $$($(1))
endef

# 1: use the zlib-ng vendored under ext/zlib-ng. 0: use a host-installed one
# (Homebrew on macOS, system package on Linux).
ZLIBNG_USE_VENDORED ?= 1

# Optimization level of a COVERAGE=1 build; see COVERAGE_FLAGS in the top-level
# Makefile.
COVERAGE_OPT ?= -O0

# htslib's own link dependencies, from the file its build writes (`NAME = value`
# lines) and each Makefile names in HTSLIB_STATIC_MK. Recursive, so that a link recipe
# reads the file after htslib is built. A missing file reads as empty.
HTSLIB_static_LIBS    = $(shell sed -n 's/^HTSLIB_static_LIBS = //p' $(HTSLIB_STATIC_MK) 2>/dev/null)
HTSLIB_static_LDFLAGS = $(shell sed -n 's/^HTSLIB_static_LDFLAGS = //p' $(HTSLIB_STATIC_MK) 2>/dev/null)

ifneq ($(IS_ARM),)
    # The SSE feature macros bwa-mem3's sources test for, defined on ARM so that they
    # take their sse2neon paths.
    SSE2NEON_FLAGS = -D__SSE__=1 -D__SSE2__=1 -D__SSE3__=1 -D__SSSE3__=1 -D__SSE4_1__=1 -D__SSE4_2__=1

    # Default -mtune model on Linux; macOS keeps the compiler's default. Each
    # Makefile then drops it if a compiler it runs rejects it. ARM_TUNE is
    # described in the top-level Makefile.
    ifneq ($(UNAME_S),Darwin)
        ARM_TUNE ?= neoverse-v2
    endif
    # Recursive, so that it sees ARM_TUNE after that check.
    ARM_TUNE_FLAGS = $(if $(ARM_CPU),-mcpu=$(ARM_CPU),$(if $(ARM_TUNE),-mtune=$(ARM_TUNE)))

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
endif

# `make print-<VAR>` prints any variable's expanded value. The make_*.sh scripts in
# test/regression use it to read the lists of either Makefile instead of copying them.
print-%:
	@echo '$($*)'
