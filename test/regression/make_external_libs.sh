#!/usr/bin/env bash
# test/regression/make_external_libs.sh
#
# Regression: with HTS_LIB or MIMALLOC_LIB naming an installed library, as
# packagers do, make neither removes nor rebuilds it, and does not start the
# bundled library's build.
#
# Was: the rules that build the bundled libraries had $(HTS_LIB) and
# $(MIMALLOC_LIB) as their targets, so they applied to an installed library too.
# Once those rules depended on a stamp, which is always newer than an installed
# library on a first build, make deleted the installed htslib and built the
# bundled htslib and mimalloc.
#
# Runs in a scratch tree (the real Makefile and common.mk, empty sources, stub build tools that
# record that they ran), so nothing is compiled and the real tree is not touched.
#
# Inputs:
#   MAKE — make binary (default: make)
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

MAKE="${MAKE:-make}"

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
tree="$tmp/tree"
mkdir -p "$tree/src" "$tree/ext/htslib/htslib" "$tree/ext/mimalloc/include" "$tmp/bin" "$tmp/prefix"
cp Makefile common.mk version.txt "$tree/"
for f in src/*.c src/*.cpp; do
    : > "$tree/$f"
done
# What the source stamps read, and what the mimalloc rule requires.
echo '#define HTS_VERSION 1' > "$tree/ext/htslib/htslib/hts.h"
echo '#define MI_MALLOC_VERSION 1' > "$tree/ext/mimalloc/include/mimalloc.h"
: > "$tree/ext/mimalloc/CMakeLists.txt"
for tool in autoreconf cmake; do
    printf '#!/bin/sh\necho %s >> "%s"\nexit 1\n' "$tool" "$tmp/ran" > "$tmp/bin/$tool"
    chmod +x "$tmp/bin/$tool"
done

run_make() { # <make args...>
    PATH="$tmp/bin:$PATH" "$MAKE" -C "$tree" ALLOW_UNSUPPORTED_COMPILER=1 LTO=off PGO=off \
        VERSION_STRING=x ZLIBNG_USE_VENDORED=0 LIBSAIS_OBJS= \
        HTS_LIB="$tmp/prefix/HTS_LIB.so" MIMALLOC_LIB="$tmp/prefix/MIMALLOC_LIB.so" "$@" > "$tmp/log" 2>&1
}

for var in HTS_LIB MIMALLOC_LIB; do
    echo installed > "$tmp/prefix/$var.so"
    touch -t 202001010000 "$tmp/prefix/$var.so"
done

fail=0

# Building the installed file itself is what a real build does first, so nothing
# may happen.
for var in HTS_LIB MIMALLOC_LIB; do
    rm -f "$tmp/ran"
    if ! run_make "$tmp/prefix/$var.so" || [[ -e "$tmp/ran" ]]; then
        tail -n 20 "$tmp/log"
        echo "FAIL: make tried to build the installed library named by $var"
        fail=1
    fi
done

# The goals that link bwa-mem3 must not reach the bundled libraries' rules. A dry
# run prints the submodule check that each of those rules starts or ends with.
for platform in "UNAME_M=x86_64 UNAME_S=Linux arch=avx2" "UNAME_M=aarch64 UNAME_S=Linux arch=arm64"; do
    for goal in bwa-mem3 all-single single; do
        [[ $goal != single || $platform == *x86_64* ]] || continue # x86 only
        # shellcheck disable=SC2086 # one make argument per word
        if ! run_make -n $platform "$goal"; then
            tail -n 20 "$tmp/log"
            echo "FAIL: 'make -n $platform $goal' failed"
            fail=1
        elif grep -qE 'ext/mimalloc/CMakeLists\.txt|ext/htslib/htscodecs\.mk' "$tmp/log"; then
            echo "FAIL: 'make -n $platform $goal' builds a bundled library although an installed one is named"
            fail=1
        fi
    done
done

# The test binaries still build the bundled htslib. That must not remove the
# installed one. The stub autoreconf makes this build fail.
rm -f "$tmp/ran" "$tree/ext/.htslib-source"
run_make ext/htslib/libhts.a || true
if ! grep -qs autoreconf "$tmp/ran"; then
    echo "FAIL: 'make ext/htslib/libhts.a' did not start the bundled build, so the check below proves nothing"
    fail=1
fi

for var in HTS_LIB MIMALLOC_LIB; do
    if [[ "$(cat "$tmp/prefix/$var.so" 2> /dev/null)" != installed ]]; then
        echo "FAIL: make removed or replaced the installed library named by $var"
        fail=1
    fi
done

if ((fail != 0)); then
    echo "FAIL: make_external_libs"
    exit 1
fi
echo "PASS: make leaves an installed htslib and mimalloc alone"
