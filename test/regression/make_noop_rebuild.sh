#!/usr/bin/env bash
# test/regression/make_noop_rebuild.sh
#
# Regression: a second `make` with the same flags compiles and links nothing, a
# change of link flags alone relinks without compiling, a changed compile flag or
# compiler version recompiles, a direct goal after the default one recompiles
# nothing whatever flags the environment sets, and reading the Makefile does not
# run git.
#
# Was: the arm64 target deleted every src/*.o and libbwa.a before each build, so
# on macOS and Linux arm64 every `make` recompiled the whole tree, and the x86
# default build linked in the phony all-single target, so every `make` relinked.
# Both hid that no stamp recorded what was linked or the compiler's version, which
# .build-link and .build-flags now do. VERSION_STRING was a `:=` $(shell), so
# scripts/version.sh ran git on every make, `make clean` and `make print-<VAR>`
# included. A CPPFLAGS, CXXFLAGS, CFLAGS, LDFLAGS or INCLUDES from the environment got
# the Makefile's own flags appended again by each recursive make, so the default goal
# (built by one) and a direct goal recorded different flags and each recompiled the
# other's objects. htslib was configured and built before make started any goal, to
# -include its htslib_static.mk; a clean build now builds it alongside the compiles,
# so the first link and .build-link must still carry the dependencies that file lists.
#
# Run against a built tree. An LTO link of bwa-mem3 takes most of a minute, so a
# tree built with LTO is relinked once, and the link-flag and arch-switch cases run
# on the built tree only where the build has no LTO. Those cases, the
# environment-flags and the htslib checks also use a scratch copy of the Makefile
# with empty sources and a stub compiler, so they run the x86 and arm64 builds on
# any host and leave the tree alone.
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

# Set COMPILES and LINKS to the number of source compiles and bwa-mem3 links in the
# log.
count() {
    COMPILES="$(grep -cE ' -c .* [^ ]+\.(c|cpp) ' "$tmp/log" || true)"
    LINKS="$(grep -cE ' src/main\.o .* -o bwa-mem3' "$tmp/log" || true)"
}

build() { # [make args...]
    if ! "$MAKE" ${make_args[@]+"${make_args[@]}"} "$@" > "$tmp/log" 2>&1; then
        tail -n 40 "$tmp/log"
        echo "FAIL: 'make ${MAKE_ARGS:-} $*' failed — a build failure, not a rebuild finding"
        exit 1
    fi
    count
}

value() { # <variable>: its value; a NOTE printed while reading the Makefile comes first
    "$MAKE" ${make_args[@]+"${make_args[@]}"} -s "print-$1" | tail -n 1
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

# Compile flags and compiler version, on one object and a stamp of this script's
# own so that the rest of the tree stays up to date. The compiler is a wrapper
# whose --version text can be changed; it also logs how often it is asked for it.
read -r -a REAL_CXX <<< "$(value CXX)"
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

# That leaves an object the wrapper built. Rebuilding it is the one compile and link
# every tree gets here. It also shows that the patterns in count() match real
# lines: if they did not, every count would be a vacuous 0.
rm -f src/kstring.o
build
if ((COMPILES < 1 || LINKS < 1)); then
    echo "FAIL: rebuilding src/kstring.o showed $COMPILES compiles and $LINKS links — the patterns match nothing"
    exit 1
fi

build
expect "unchanged tree" 0

# Each of these relinks, so they run here only where that is quick; the scratch
# tree below runs them for every build.
lto="$(value BWA_LTO_MODE)"
if [[ -z "$lto" ]]; then
    echo "FAIL: 'make print-BWA_LTO_MODE' printed nothing"
    exit 1
fi
if [[ "$lto" == off ]]; then
    # LIBS_EXTRA=-lm also drops arm64 macOS's default -framework Accelerate, until
    # the last build here restores it. The sleeps, here and below, are for GNU Make
    # 3.81 (macOS), which compares whole seconds and would take a stamp written in
    # the same second as the last link for an old one.
    sleep 1
    build LIBS_EXTRA=-lm
    expect "changed LIBS_EXTRA" 1
    sleep 1
    ldflags="$(value LDFLAGS)"
    build "LDFLAGS=$ldflags -L."
    expect "changed LDFLAGS" 1
    sleep 1
    build
    expect "link flags restored" 1
else
    echo "SKIP: link flags on the built tree (BWA_LTO_MODE=$lto; see the scratch tree)"
fi

# The default x86 build links the kernel objects of every tier, an arch= build of
# the baseline tier the same objects through libbwa.a only, under the same name.
# Both compile the same objects with the same flags. The stamp's own text is checked
# too, whether or not the build has LTO: the last build above was a default one.
tier_objs="$(value KERNEL_TIER_OBJS)"
if [[ -n "$tier_objs" && " ${MAKE_ARGS:-} " != *" arch="* ]] && ! grep -qF -- "$tier_objs" .build-link; then
    echo "FAIL: .build-link does not record the kernel-tier objects of the default build"
    fail=1
fi
if [[ "$lto" == off && -n "$tier_objs" && " ${MAKE_ARGS:-} " != *" arch="* ]]; then
    baseline="$(value BASELINE_ARCH)"
    sleep 1
    build "arch=$baseline"
    expect "arch=$baseline after the default build" 1
    sleep 1
    build
    expect "default build after arch=$baseline" 1
else
    echo "SKIP: default build after an arch= build (needs x86, no LTO and no arch= in MAKE_ARGS)"
fi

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
floor_off="$(value ALLOW_UNSUPPORTED_COMPILER)"
if [[ "$floor_off" == 1 ]] || "${REAL_CXX[@]}" --version | sed -n 1p | grep -q clang; then want=1; fi
if ((probes != want)); then
    echo "FAIL: 'make print-OBJS' ran the compiler's --version $probes times, want $want"
    fail=1
fi

# Environment flags and htslib, in a scratch tree: the real Makefile, empty sources,
# a compiler and archiver that only create their output, and an htslib whose configure
# and Makefile do the same.
fx="$tmp/tree"
mkdir -p "$fx/bin" "$fx/src" "$fx/test" "$fx/ext/htslib/htslib" "$fx/ext/libsais/src" "$fx/ext/libsais/include"
cp Makefile common.mk version.txt "$fx/"
for f in src/*.c src/*.cpp test/kt_for_pool_test.cpp \
    ext/libsais/src/libsais.c ext/libsais/src/libsais64.c ext/libsais/include/libsais64.h; do
    : > "$fx/$f"
done
cat > "$fx/bin/cc" << 'STUB'
#!/bin/sh
while [ $# -gt 0 ]; do
    [ "$1" != -o ] || : > "$2"
    shift
done
STUB
# shellcheck disable=SC2016 # "$2" is for the stub, not this script.
printf '#!/bin/sh\n: > "$2"\n' > "$fx/bin/ar"
printf '#!/bin/sh\n' > "$fx/bin/autoreconf"
printf '#!/bin/sh\n: > config.mk\n' > "$fx/ext/htslib/configure"
chmod +x "$fx/bin/cc" "$fx/bin/ar" "$fx/bin/autoreconf" "$fx/ext/htslib/configure"
echo '#define HTS_VERSION 1' > "$fx/ext/htslib/htslib/hts.h"
cat > "$fx/ext/htslib/Makefile" << 'STUB'
libhts.a:
	sleep 1; : > $@
htslib_static.mk: libhts.a
	printf 'HTSLIB_static_LIBS = -lfixture\nHTSLIB_static_LDFLAGS = -Lfixture\n' > $@
STUB

fixture_build() { # <machine> [make args...]
    local machine=$1
    shift
    sleep 1 # as above: a stamp rewritten in the second of the last build looks old
    if ! CPPFLAGS=-DENV_CPP CXXFLAGS=-DENV_CXX CFLAGS=-DENV_C LDFLAGS=-Lenv \
        INCLUDES=-Ienv PATH="$fx/bin:$PATH" \
        "$MAKE" -C "$fx" "UNAME_M=$machine" UNAME_S=Linux CXX="$fx/bin/cc" CC="$fx/bin/cc" AR="$fx/bin/ar" \
        ALLOW_UNSUPPORTED_COMPILER=1 LTO=off PGO=off USE_MIMALLOC=0 ZLIBNG_USE_VENDORED=0 \
        VERSION_STRING=fixture "$@" > "$tmp/log" 2>&1; then
        tail -n 40 "$tmp/log"
        echo "FAIL: 'make $*' failed in the $machine scratch tree"
        exit 1
    fi
    count
    # Only src/: a direct goal does compile its own test source.
    COMPILES="$(grep -cE ' -c .* src/[^ ]+\.(c|cpp) ' "$tmp/log" || true)"
}

clean_fixture() {
    find "$fx" \( -name '*.o' -o -name '*.a' -o -name '.build-*' \) -exec rm -f {} +
    rm -f "$fx/ext/htslib/htslib_static.mk"
}

once() { # <command line> <flag...>
    local line="$1" flag n
    shift
    for flag in "$@"; do
        n="$(tr ' ' '\n' <<< "$line" | grep -cxF -e "$flag" || true)"
        if ((n != 1)); then
            echo "FAIL: $machine scratch tree: $flag appears $n times, want 1, in: $line"
            fail=1
        fi
    done
}

for machine in x86_64 aarch64; do
    # The default x86 build is a recursive make with arch=<baseline>; a direct goal
    # has to name it to ask for the same objects.
    direct=(kt_for_pool_test)
    [[ $machine == x86_64 ]] && direct+=(arch=avx2)
    clean_fixture
    fixture_build "$machine" src/kthread.o
    if [[ -e $fx/ext/htslib/libhts.a ]]; then
        echo "FAIL: $machine scratch tree: 'make src/kthread.o' built htslib"
        fail=1
    fi
    fixture_build "$machine" -j4
    if ((COMPILES < 1 || LINKS != 1)); then
        echo "FAIL: $machine scratch tree: a clean build showed $COMPILES compiles and $LINKS links"
        exit 1
    fi
    once "$(grep -E ' src/main\.o .* -o bwa-mem3' "$tmp/log")" \
        -lfixture -Lfixture -DENV_CPP -DENV_CXX -Lenv -DENABLE_PREFETCH
    once "$(grep -E ' -c .* src/fr_fastq\.c ' "$tmp/log" | head -n 1)" -DENV_C -DENV_CPP -Ienv -Isrc
    for dep in -lfixture -Lfixture; do
        if ! grep -qE -- "[| ]${dep}[| ]" "$fx/.build-link"; then
            echo "FAIL: $machine scratch tree: .build-link of a clean build lacks htslib's $dep"
            fail=1
        fi
    done
    fixture_build "$machine"
    expect "environment flags, $machine: unchanged tree" 0
    # Link flags are in no object's stamp: a change relinks and compiles nothing.
    # One changes at a time, so that neither hides the other.
    fixture_build "$machine" LIBS_EXTRA=-lprobe
    expect "link flags, $machine: changed LIBS_EXTRA" 1
    once "$(grep -E ' src/main\.o .* -o bwa-mem3' "$tmp/log")" -lprobe
    fixture_build "$machine" LIBS_EXTRA=-lprobe "LDFLAGS=-Lenv -Lprobe"
    expect "link flags, $machine: changed LDFLAGS" 1
    once "$(grep -E ' src/main\.o .* -o bwa-mem3' "$tmp/log")" -lprobe -Lprobe
    fixture_build "$machine"
    expect "link flags, $machine: restored" 1
    # As on the built tree above: the two x86 builds write the same file.
    if [[ $machine == x86_64 ]]; then
        fixture_build "$machine" arch=avx2
        expect "scratch tree: arch=avx2 after the default build" 1
        fixture_build "$machine"
        expect "scratch tree: default build after arch=avx2" 1
    fi
    fixture_build "$machine" "${direct[@]}"
    expect "environment flags, $machine: ${direct[*]} after the default build" 0
    if ! grep -q -- ' -o kt_for_pool_test' "$tmp/log"; then
        echo "FAIL: $machine scratch tree: '${direct[*]}' did not link kt_for_pool_test"
        fail=1
    fi
    fixture_build "$machine"
    expect "environment flags, $machine: default build after ${direct[*]}" 0

    # The Makefile adds to CFLAGS and LDFLAGS only in builds like ASAN=1. LDFLAGS is
    # not in the compile stamp, so count its flag in the link stamp's LDFLAGS field.
    fixture_build "$machine" ASAN=1
    fixture_build "$machine" ASAN=1 "${direct[@]}"
    expect "environment flags, $machine ASAN=1: ${direct[*]} after the default build" 0
    fixture_build "$machine" ASAN=1
    expect "environment flags, $machine ASAN=1: default build after ${direct[*]}" 0
    once "$(cut -d'|' -f2 "$fx/.build-link")" -fsanitize=address -Lenv

    # A test linked before anything else built htslib needs its dependencies too.
    clean_fixture
    fixture_build "$machine" "${direct[@]}"
    once "$(grep -- ' -o kt_for_pool_test' "$tmp/log")" -lfixture -Lfixture
done

# A dry run of lto-build passes its sub-make -n (make_c_opt_level.sh checks that);
# a real one must still build. The sub-make takes its platform from the host.
case "$(uname -m)" in
    arm64 | aarch64) fixture_build aarch64 lto-build LTO_ARCH=arm64 ;;
    *) fixture_build x86_64 lto-build LTO_ARCH=avx2 ;;
esac
if [[ ! -e $fx/bwa-mem3.lto ]]; then
    echo "FAIL: 'make lto-build' built no bwa-mem3.lto in the scratch tree"
    fail=1
fi

if ((fail != 0)); then
    echo "FAIL: make_noop_rebuild"
    exit 1
fi
echo "PASS: an unchanged tree rebuilds nothing, changed link inputs only relink, environment flags are added once, and a clean build links htslib's dependencies"
