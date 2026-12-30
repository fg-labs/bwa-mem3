#!/usr/bin/env bash
# test/regression/make_noop_rebuild.sh
#
# Regression: a second `make` with the same flags compiles and links nothing, a
# change of link flags alone relinks without compiling, a changed compile flag or
# compiler version recompiles, and reading the Makefile does not run git.
#
# Was: the arm64 target deleted every src/*.o and libbwa.a before each build, so
# on macOS and Linux arm64 every `make` recompiled the whole tree, and the x86
# default build linked in the phony all-single target, so every `make` relinked.
# Both hid that no stamp recorded what was linked or the compiler's version, which
# .build-link and .build-flags now do. VERSION_STRING was a `:=` $(shell), so
# scripts/version.sh ran git on every make, `make clean` and `make print-<VAR>`
# included.
#
# Run against a built tree: the first make below brings it up to date.
#
# Inputs:
#   MAKE      — make binary (default: make)
#   MAKE_ARGS — extra make arguments, e.g. "arch=avx2 USE_MIMALLOC=1". Pass the
#               flags the tree was built with, or everything is rebuilt first.
#               Must not set LIBS_EXTRA, LDFLAGS or FLAGS_STAMP.
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

MAKE="${MAKE:-make}"
read -r -a make_args <<< "${MAKE_ARGS:-}"

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
fail=0

# Build, then set COMPILES and LINKS to the number of source compiles and bwa-mem3
# links make ran.
build() { # [make args...]
    if ! "$MAKE" ${make_args[@]+"${make_args[@]}"} "$@" > "$tmp/log" 2>&1; then
        tail -n 40 "$tmp/log"
        echo "FAIL: 'make ${MAKE_ARGS:-} $*' failed — a build failure, not a rebuild finding"
        exit 1
    fi
    COMPILES="$(grep -cE ' -c .* [^ ]+\.(c|cpp) ' "$tmp/log" || true)"
    LINKS="$(grep -cE ' src/main\.o .* -o bwa-mem3' "$tmp/log" || true)"
}

expect() { # <label> <links>
    if ((COMPILES != 0)); then
        echo "FAIL: $1 compiled $COMPILES sources, want 0"
        fail=1
    fi
    if ((LINKS != $2)); then
        echo "FAIL: $1 linked bwa-mem3 $LINKS times, want $2"
        fail=1
    fi
    echo "$1: $COMPILES compiles, $LINKS links"
}

# The patterns above must match real lines, or every count below is a vacuous 0.
rm -f src/main.o
build
if ((COMPILES < 1 || LINKS < 1)); then
    echo "FAIL: rebuilding src/main.o showed $COMPILES compiles and $LINKS links — the patterns match nothing"
    exit 1
fi

build
expect "unchanged tree" 0
# LIBS_EXTRA=-lm also drops arm64 macOS's default -framework Accelerate, until the
# last build here restores it. The sleeps, here and below, are for GNU Make 3.81
# (macOS), which compares whole seconds and would take a stamp written in the same
# second as the last link for an old one.
sleep 1
build LIBS_EXTRA=-lm
expect "changed LIBS_EXTRA" 1
sleep 1
ldflags="$("$MAKE" ${make_args[@]+"${make_args[@]}"} -s print-LDFLAGS)"
build "LDFLAGS=$ldflags -L."
expect "changed LDFLAGS" 1
sleep 1
build
expect "link flags restored" 1

# The default x86 build links the kernel objects of every tier, an arch= build of
# the baseline tier the same objects through libbwa.a only, under the same name.
# With CPPFLAGS or the like in the environment, the two builds pass those flags a
# different number of times and so relink whatever the stamp holds; the stamp's own
# text is therefore checked too, and compiles are not.
tier_objs="$("$MAKE" ${make_args[@]+"${make_args[@]}"} -s print-KERNEL_TIER_OBJS)"
if [[ -n "$tier_objs" && " ${MAKE_ARGS:-} " != *" arch="* ]]; then
    baseline="$("$MAKE" ${make_args[@]+"${make_args[@]}"} -s print-BASELINE_ARCH)"
    sleep 1
    build "arch=$baseline"
    sleep 1
    build
    if ((LINKS != 1)); then
        echo "FAIL: default build after arch=$baseline linked bwa-mem3 $LINKS times, want 1"
        fail=1
    fi
    if ! grep -qF -- "$tier_objs" .build-link; then
        echo "FAIL: .build-link does not record the kernel-tier objects of the default build"
        fail=1
    fi
    echo "default build after arch=$baseline: $COMPILES compiles, $LINKS links"
else
    echo "SKIP: default build after an arch= build (needs x86 and no arch= in MAKE_ARGS)"
fi

# Compile flags and compiler version, on one object and a stamp of this script's
# own so that the rest of the tree stays up to date. The compiler is a wrapper
# whose --version text can be changed; it also logs how often it is asked for it.
read -r -a REAL_CXX <<< "$("$MAKE" ${make_args[@]+"${make_args[@]}"} -s print-CXX)"
mkdir "$tmp/bin"
{
    echo '#!/bin/bash'
    printf 'real=('
    printf ' %q' "${REAL_CXX[@]}"
    echo ' )'
    cat << 'STUB'
if [[ "$*" == --version ]]; then
    echo x >> "$VERSION_LOG"
    "${real[@]}" --version | sed "1s/\$/ ${BANNER_SUFFIX:-}/"
    exit
fi
exec "${real[@]}" "$@"
STUB
} > "$tmp/bin/cxx"
chmod +x "$tmp/bin/cxx"
export VERSION_LOG="$tmp/version.log"

object() { # <label> <want compiles> [make args...]
    local label="$1" want="$2"
    shift 2
    sleep 1
    build "CXX=$tmp/bin/cxx" "FLAGS_STAMP=$tmp/flags" src/kstring.o "$@"
    if ((COMPILES != want)); then
        echo "FAIL: $label compiled src/kstring.o $COMPILES times, want $want"
        fail=1
    fi
    echo "$label: $COMPILES compiles"
}
object "one object, new stamp" 1
object "one object, unchanged" 0
object "one object, changed compile flag" 1 EXTRA_CXXFLAGS=-DBWA_NOOP_REBUILD_PROBE
object "one object, flag restored" 1
BANNER_SUFFIX=upgraded object "one object, changed compiler version" 1
rm -f src/kstring.o
build

cat > "$tmp/bin/git" << 'STUB'
#!/bin/sh
echo "$*" >> "$GIT_LOG"
exit 1
STUB
chmod +x "$tmp/bin/git"
: > "$tmp/git.log"
: > "$VERSION_LOG"
if ! GIT_LOG="$tmp/git.log" PATH="$tmp/bin:$PATH" \
    "$MAKE" ${make_args[@]+"${make_args[@]}"} "CXX=$tmp/bin/cxx" -s print-OBJS > /dev/null; then
    echo "FAIL: 'make print-OBJS' failed"
    fail=1
elif [[ -s "$tmp/git.log" ]]; then
    echo "FAIL: 'make print-OBJS' ran git $(wc -l < "$tmp/git.log" | tr -d ' ') times, want 0"
    fail=1
fi
# A compiler that is not clang is asked once more, for the rest of its text, by
# the version floor, which ALLOW_UNSUPPORTED_COMPILER=1 turns off.
probes="$(wc -l < "$VERSION_LOG" | tr -d ' ')"
want=2
floor_off="$("$MAKE" ${make_args[@]+"${make_args[@]}"} -s print-ALLOW_UNSUPPORTED_COMPILER)"
if [[ "$floor_off" == 1 ]] || "${REAL_CXX[@]}" --version | sed -n 1p | grep -q clang; then want=1; fi
if ((probes != want)); then
    echo "FAIL: 'make print-OBJS' ran the compiler's --version $probes times, want $want"
    fail=1
fi

if ((fail != 0)); then
    echo "FAIL: make_noop_rebuild"
    exit 1
fi
echo "PASS: an unchanged tree rebuilds nothing, and changed link inputs only relink"
