#!/usr/bin/env bash
# test/regression/make_arm_settings.sh
#
# The ARM_TUNE, ARM_CPU and ARM_CACHE_LINE settings, which common.mk shares
# between the top-level Makefile and test/Makefile: the default tuning, dropping it
# when a compiler rejects it, and refusing a cache-line size that is not 64 or 128
# (a bad one makes an aligned allocation return NULL, which is then dereferenced).
#
# Prints variables for a simulated arm64 host, with `true` and `false` as compilers
# that accept and reject the default, so it builds nothing.
#
# Inputs:
#   MAKE — make binary (default: make)
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

MAKE="${MAKE:-make}"
unset ARM_TUNE ARM_CPU ARM_CACHE_LINE CPPFLAGS MAKEFLAGS MFLAGS MAKEOVERRIDES

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
fail=0

# TEST_FLAGS_STAMP: test/Makefile writes its stamp at parse time.
print_cppflags() { # <dir> <os> [make args...]
    local dir="$1" os="$2"
    shift 2
    "$MAKE" -s -C "$dir" UNAME_M=aarch64 "UNAME_S=$os" LTO=off PGO=off ALLOW_UNSUPPORTED_COMPILER=1 \
        LIBOMP_PREFIX=/x LIBDEFLATE_PREFIX=/x TEST_FLAGS_STAMP="$tmp/stamp" CC=true CXX=true "$@" \
        print-CPPFLAGS 2> "$tmp/err"
}

expect() { # <want flags> <dir> <os> [make args...]
    local want="$1" out got
    shift
    if ! out="$(print_cppflags "$@")"; then
        cat "$tmp/err"
        echo "FAIL: make failed for: $*"
        fail=1
        return
    fi
    got="$(tail -n 1 <<< "$out" | tr ' ' '\n' | grep -E '^-(mcpu|mtune|DCACHE_LINE_BYTES)=' | tr '\n' ' ' || true)"
    if [[ "$got" != "$want " ]]; then
        echo "FAIL: '$got' in CPPFLAGS, want '$want', for: $*"
        fail=1
    fi
}

expect_error() { # <message> <dir> [make args...]
    local message="$1" dir="$2"
    shift 2
    if print_cppflags "$dir" Linux "$@" > /dev/null; then
        echo "FAIL: $dir/Makefile accepted: $*"
        fail=1
    elif ! grep -q "$message" "$tmp/err"; then
        cat "$tmp/err"
        echo "FAIL: $dir/Makefile stopped without '$message' for: $*"
        fail=1
    fi
}

line128=-DCACHE_LINE_BYTES=128
for dir in . test; do
    # The top-level Makefile adds the tuning first, test/Makefile the line size.
    both() { if [[ $dir == . ]]; then echo "$1 $line128"; else echo "$line128 $1"; fi; }
    expect "$(both -mtune=neoverse-v2)" "$dir" Linux
    expect "$line128" "$dir" Darwin
    expect "$line128" "$dir" Linux ARM_TUNE=
    expect "$line128" "$dir" Linux CXX=false
    expect "$(both -mtune=foo)" "$dir" Linux ARM_TUNE=foo CXX=false
    expect "$(both -mcpu=bar)" "$dir" Linux ARM_TUNE=foo ARM_CPU=bar
    expect "-DCACHE_LINE_BYTES=64" "$dir" Darwin ARM_CACHE_LINE=64
    expect_error 'must be 64 or 128' "$dir" ARM_CACHE_LINE=7
    expect_error 'must be 64 or 128' "$dir" ARM_CACHE_LINE=%
    expect_error 'must be a single value' "$dir" ARM_CACHE_LINE=
    expect_error 'must be a single value' "$dir" 'ARM_CACHE_LINE=64 128'
done
# Only the top-level Makefile compiles C with these flags, so only it checks $(CC).
expect "$line128" . Linux CC=false
expect "$line128 -mtune=neoverse-v2" test Linux CC=false

if ((fail != 0)); then
    echo "FAIL: make_arm_settings"
    exit 1
fi
echo "PASS: ARM tuning defaults, fallbacks and cache-line checks hold in both Makefiles"
