#!/usr/bin/env bash
# test/regression/make_brew_prefix.sh
#
# Regression: on macOS, a build asks brew for each library's prefix once, and
# a prefix set in the environment or on the command line is used instead.
#
# Was: LIBOMP_PREFIX, LIBDEFLATE_PREFIX and ZLIBNG_PREFIX were set only with
# `?= $(shell brew --prefix ...)`, which is recursive, so brew ran again at every
# reference (129 times for `make -n arm64`). Replacing that with a plain
# `:= $(shell ...)` would run brew once but ignore the environment, which the
# installation docs tell users to set. Each case below catches one of the two.
#
# Runs on any host: brew is a stub that logs its calls, UNAME_S=Darwin selects
# the macOS branches, and make only prints variables or does a dry run, so
# nothing is built.
#
# Inputs:
#   MAKE      — make binary (default: make)
#   MAKE_ARGS — extra make arguments, e.g. "CXX=clang++-19". Must not set the
#               three *_PREFIX variables, UNAME_S or UNAME_M.
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

MAKE="${MAKE:-make}"
read -r -a make_args <<< "${MAKE_ARGS:-}"

# A caller's own prefixes would hide the brew calls being counted, and LIBS is
# the variable printed below. MAKEFLAGS would carry overrides from `make test`.
unset LIBOMP_PREFIX LIBDEFLATE_PREFIX ZLIBNG_PREFIX LIBS MAKEFLAGS MFLAGS MAKEOVERRIDES

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
export BREW_LOG="$tmp/brew.log"
mkdir "$tmp/bin"
cat > "$tmp/bin/brew" << 'STUB'
#!/bin/sh
echo "$*" >> "$BREW_LOG"
echo "/stub/$2"
STUB
chmod +x "$tmp/bin/brew"
export PATH="$tmp/bin:$PATH"

fail=0

# Print LIBS from the Makefile in <dir> and check that it searches <root>/<lib>/lib
# for each library and that brew was called <calls> times per library.
check() { # <label> <dir> <root> <calls> [make args...]
    local label="$1 ($2/Makefile)" dir="$2" root="$3" calls="$4" out lib n
    shift 4
    : > "$BREW_LOG"
    # TEST_FLAGS_STAMP: test/Makefile rewrites its stamp at parse time, which
    # would make the next real build recompile every test object.
    if ! out="$("$MAKE" -s -C "$dir" ${make_args[@]+"${make_args[@]}"} \
        UNAME_S=Darwin UNAME_M=arm64 ZLIBNG_USE_VENDORED=0 LTO=off PGO=off \
        ALLOW_UNSUPPORTED_COMPILER=1 TEST_FLAGS_STAMP="$tmp/stamp" "$@" print-LIBS)"; then
        echo "FAIL: $label: 'make print-LIBS' failed"
        fail=1
        return
    fi
    for lib in libomp libdeflate zlib-ng; do
        if [[ " $out " != *" -L$root/$lib/lib "* ]]; then
            echo "FAIL: $label: no -L$root/$lib/lib in LIBS: $out"
            fail=1
        fi
        n="$(grep -cxF -e "--prefix $lib" "$BREW_LOG" || true)"
        if [[ "$n" != "$calls" ]]; then
            echo "FAIL: $label: brew --prefix $lib ran $n times, want $calls"
            fail=1
        fi
    done
}

for dir in . test; do
    check "no override" "$dir" /stub 1
    LIBOMP_PREFIX=/env/libomp LIBDEFLATE_PREFIX=/env/libdeflate ZLIBNG_PREFIX=/env/zlib-ng \
        check "environment" "$dir" /env 0
    check "command line" "$dir" /cli 0 \
        LIBOMP_PREFIX=/cli/libomp LIBDEFLATE_PREFIX=/cli/libdeflate ZLIBNG_PREFIX=/cli/zlib-ng
done

# A build recurses into sub-makes, which must take the prefix from their parent. A
# dry run is enough: make runs the lines that call $(MAKE) even under -n.
: > "$BREW_LOG"
if ! "$MAKE" -n ${make_args[@]+"${make_args[@]}"} UNAME_S=Darwin UNAME_M=arm64 \
    ZLIBNG_USE_VENDORED=0 LTO=off PGO=off ALLOW_UNSUPPORTED_COMPILER=1 arm64 > "$tmp/log" 2>&1; then
    tail -n 20 "$tmp/log"
    echo "FAIL: 'make -n arm64' failed"
    fail=1
elif ! grep -q -- ' src/main\.o .*-o bwa-mem3' "$tmp/log"; then
    echo "FAIL: 'make -n arm64' did not reach the sub-make's link line"
    fail=1
fi
for lib in libomp libdeflate zlib-ng; do
    n="$(grep -cxF -e "--prefix $lib" "$BREW_LOG" || true)"
    if [[ "$n" != 1 ]]; then
        echo "FAIL: 'make -n arm64' ran brew --prefix $lib $n times, want 1"
        fail=1
    fi
done

if ((fail != 0)); then
    echo "FAIL: make_brew_prefix"
    exit 1
fi
echo "PASS: brew runs once per library, and an environment or command-line prefix replaces it"
