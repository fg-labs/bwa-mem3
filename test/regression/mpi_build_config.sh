#!/usr/bin/env bash
# test/regression/mpi_build_config.sh [repo root]
#
# MPI build decisions without MPI or a recursive build: fake Open MPI/MPICH
# wrappers supply flags, and a fake compiler accepts or refuses the actual
# probe program. Automatic detection skips a missing/broken MPI, USE_MPI=0
# never probes, and USE_MPI=1 requires MPI but leaves link errors to the build.
# Also pin complete probe argv, flag separation and non-system rpaths. A tiny
# synthetic archive tests real C++ linking with absolute and -L/-l libraries.
#
# Inputs: MAKE (optional, default make), CXX (default c++), AR (default ar),
# TMPDIR (optional). No MPI installation is needed. The optional root
# argument permits running these same checks on a scratch mutant Makefile.
set -euo pipefail

ROOT=$(cd "${1:-$(dirname "${BASH_SOURCE[0]}")/../..}" && pwd)
MAKE=${MAKE:-make}
WORK=$(mktemp -d "${TMPDIR:-/tmp}/bwamem3-mpi-build.XXXXXX")
trap 'rm -rf "$WORK"' EXIT
# Absolute, since the make queries run in $ROOT (make -C) and are handed paths
# under it: a relative TMPDIR would point them elsewhere.
WORK=$(cd "$WORK" && pwd)
fail() {
    echo "FAIL: $*"
    exit 1
}

cat > "$WORK/mpicc" << 'SH'
#!/bin/sh
case "$FAKE_MPI_FAMILY:$1" in
    ompi:--showme:compile) printf '%s\n' "$FAKE_MPI_COMPILE" ;;
    ompi:--showme:link) printf '%s\n' "$FAKE_MPI_LINK" ;;
    mpich:-compile_info | mpich:-link_info) printf 'cc %s %s\n' "$FAKE_MPI_COMPILE" "$FAKE_MPI_LINK" ;;
    mpichwrapped:-compile_info | mpichwrapped:-link_info) printf 'ccache gcc %s %s\n' "$FAKE_MPI_COMPILE" "$FAKE_MPI_LINK" ;;
    *) exit 1 ;;
esac
SH
cat > "$WORK/cxx" << 'SH'
#!/bin/sh
printf '%s\n' "$@" > "$FAKE_MPI_ARGV_LOG"
[ "$1" = -x ] || exit 2
cat > "$FAKE_MPI_PROBE_LOG"
grep -q '#include <mpi.h>' "$FAKE_MPI_PROBE_LOG" || exit 2
grep -q 'MPI_Init' "$FAKE_MPI_PROBE_LOG" || exit 2
grep -q 'MPI_Finalize' "$FAKE_MPI_PROBE_LOG" || exit 2
[ "$FAKE_MPI_PROBE" = pass ]
SH
chmod +x "$WORK/mpicc"
export FAKE_MPI_FAMILY=ompi FAKE_MPI_COMPILE='-I/mpi/include -DMPI_TEST=1 -pthread'
export FAKE_MPI_LINK='-L/mpi/lib -lmpi' FAKE_MPI_PROBE=pass FAKE_MPI_PROBE_LOG="$WORK/probe.log"
export FAKE_MPI_ARGV_LOG="$WORK/probe.argv"

flags() { sh "$ROOT/scripts/mpi_flags.sh" "$1" "$WORK/mpicc"; }
# mpichwrapped: MPICH with MPICH_CC='ccache gcc', whose command is two words.
for family in ompi mpich mpichwrapped; do
    export FAKE_MPI_FAMILY=$family
    got=$(flags compile) || fail "$family compile flags were refused"
    [[ " $got " == *' -I/mpi/include '* && " $got " == *' -DMPI_TEST=1 '* && " $got " == *' -pthread '* ]] \
        || fail "$family lost compile flags: $got"
    [[ " $got " != *' -L'* && " $got " != *' -lmpi '* && " $got " != *' cc '* ]] \
        || fail "$family leaked link/compiler flags into compile flags: $got"
    got=$(flags link) || fail "$family link flags were refused"
    [[ " $got " == *' -L/mpi/lib '* && " $got " == *' -lmpi '* && " $got " == *' -Wl,-rpath,/mpi/lib '* ]] \
        || fail "$family lost link flags or non-system rpath: $got"
    [[ " $got " != *' -I'* && " $got " != *' -DMPI_TEST=1 '* && " $got " != *' cc '* && " $got " != *' gcc '* &&
        " $got " != *' ccache '* ]] \
        || fail "$family leaked compile/compiler flags into link flags: $got"
done
export FAKE_MPI_FAMILY=ompi
for dir in /usr/lib64/openmpi/lib /usr/lib/x86_64-linux-gnu/openmpi/lib /opt/mpi/lib; do
    export FAKE_MPI_LINK="-L$dir -lmpi"
    got=$(flags link) || fail "link flags for $dir were refused"
    [[ " $got " == *" -Wl,-rpath,$dir "* ]] || fail "no rpath for non-system $dir: $got"
done
for dir in /lib /lib64 /usr/lib /usr/lib64 /lib/x86_64-linux-gnu /usr/lib/aarch64-linux-gnu; do
    export FAKE_MPI_LINK="-L$dir -lmpi"
    got=$(flags link) || fail "link flags for $dir were refused"
    [[ $got != *rpath* ]] || fail "system directory $dir gained an rpath: $got"
done
export FAKE_MPI_LINK='-L/mpi/lib -lmpi -Wl,-rpath,/keep'
got=$(flags link) || fail "existing rpath was refused"
[[ $got == "$FAKE_MPI_LINK" ]] || fail "existing rpath changed: $got"
rc=0
sh "$ROOT/scripts/mpi_flags.sh" link "$WORK/no-such-wrapper" > "$WORK/missing.flags" 2>&1 || rc=$?
[[ $rc -ne 0 && ! -s $WORK/missing.flags ]] || fail "missing MPI wrapper returned $rc or printed flags"
echo 'PASS: Open MPI/MPICH flag separation (also a wrapped MPICH compiler) and system/non-system rpaths'

# Make expands these values into another /bin/sh command, so quote for that
# shell too. Single quotes work for whitespace without Bash-only $'...' syntax.
shell_quote() {
    printf "'"
    printf '%s' "$1" | sed "s/'/'\\\\''/g"
    printf "'"
}

# Holding this included makefile old prevents a missing vendored dependency
# from starting a sub-build while print-MPI_ALL is evaluated.
# The build's own CXXFLAGS, CPPFLAGS and LDFLAGS are fixed here (a command-line
# value replaces the Makefile's), so the probe's complete argv is known: it
# compiles and links with them, as the MPI target does.
query() {
    env -u USE_MPI -u MPI_CPPFLAGS -u MPI_LIBS -u MAKEFLAGS -u MFLAGS \
        "$MAKE" -s -C "$ROOT" -o ext/htslib/htslib_static.mk \
        ALLOW_UNSUPPORTED_COMPILER=1 "CXX=sh $(shell_quote "$WORK/cxx")" CC=cc \
        CXXFLAGS=-DQUERY_CXXFLAGS CPPFLAGS=-DQUERY_CPPFLAGS LDFLAGS=-L/query/ldflags \
        "MPICC=$WORK/mpicc" "$@" print-MPI_ALL > "$WORK/query.out" 2> "$WORK/query.err"
}
# The selection is the query's whole standard output: a note goes to standard
# error, so a query such as print-CXX reads only its value.
selected() { cat "$WORK/query.out"; }
skip_noted() { # <failure message>: the skip note is on standard error, and only there
    grep -q 'NOTE: not building bwa-mem3.mpi:' "$WORK/query.err" || fail "$1"
    if grep -q 'NOTE:' "$WORK/query.out"; then fail 'the skip note went to standard output, ahead of the query value'; fi
}
probe_argv() { # The complete argv, not just the presence of one sentinel flag.
    {
        # The build's compile flags, then the C-API defines, so an MPI with
        # C++ bindings links with a C wrapper's flags.
        printf '%s\n' -x c++ -DQUERY_CXXFLAGS -DQUERY_CPPFLAGS -DOMPI_SKIP_MPICXX=1 -DMPICH_SKIP_MPICXX=1
        # Both parameters deliberately hold compiler flag words, not paths.
        for flag in $1; do printf '%s\n' "$flag"; done
        # The build's link flags before the MPI libraries.
        printf '%s\n' - -o /dev/null -x none -L/query/ldflags
        for flag in $2; do printf '%s\n' "$flag"; done
    } > "$WORK/expected.argv"
    cmp -s "$WORK/expected.argv" "$WORK/probe.argv" || {
        diff -u "$WORK/expected.argv" "$WORK/probe.argv" || true
        fail 'MPI probe dropped or reordered compile/link arguments'
    }
}
export FAKE_MPI_LINK='-L/mpi/lib -lmpi'
query || fail "working automatic MPI detection failed: $(cat "$WORK/query.err")"
[[ $(selected) == bwa-mem3.mpi && -s $WORK/probe.log ]] || fail "working automatic MPI was not probed and selected"
probe_argv "$FAKE_MPI_COMPILE" "$FAKE_MPI_LINK -Wl,-rpath,/mpi/lib"
rm -f "$WORK/probe.log"
export FAKE_MPI_PROBE=fail
query || fail "broken automatic MPI failed the default configuration"
[[ -z $(selected) && -s $WORK/probe.log ]] || fail "broken automatic MPI was not probed and skipped"
skip_noted "broken automatic MPI was skipped silently"
rm -f "$WORK/probe.log"
query USE_MPI=0 || fail 'USE_MPI=0 failed'
[[ -z $(selected) && ! -e $WORK/probe.log ]] || fail 'USE_MPI=0 selected MPI or ran the compiler'
query USE_MPI=1 || fail 'USE_MPI=1 rejected discoverable flags before attempting the build'
[[ $(selected) == bwa-mem3.mpi && ! -e $WORK/probe.log ]] || fail 'USE_MPI=1 did not leave MPI link errors to the build'
query "MPICC=$WORK/no-such-wrapper" || fail 'missing automatic MPI wrapper failed the default configuration'
[[ -z $(selected) && ! -e $WORK/probe.log ]] || fail 'missing MPI wrapper selected MPI or ran the compiler'
query USE_MPI=0 "MPICC=$WORK/no-such-wrapper" || fail 'USE_MPI=0 required a wrapper'
rc=0
query USE_MPI=1 "MPICC=$WORK/no-such-wrapper" || rc=$?
[[ $rc -ne 0 ]] || fail 'USE_MPI=1 accepted a missing MPI wrapper'
grep -q 'USE_MPI=1, but no MPI was found' "$WORK/query.err" || fail 'missing required MPI error did not explain USE_MPI=1'
export FAKE_MPI_PROBE=pass
query USE_MPI=1 "MPICC=$WORK/no-such-wrapper" MPI_CPPFLAGS=-I/explicit/include MPI_LIBS=-lexplicitmpi \
    || fail 'explicit MPI flags still required a wrapper'
[[ $(selected) == bwa-mem3.mpi && ! -e $WORK/probe.log ]] || fail 'explicit MPI flags did not select required MPI'
query "MPICC=$WORK/no-such-wrapper" MPI_CPPFLAGS=-I/explicit/include MPI_LIBS=-lexplicitmpi \
    || fail 'explicit automatic MPI flags failed'
[[ $(selected) == bwa-mem3.mpi && -s $WORK/probe.log ]] || fail 'explicit automatic MPI flags were not probed and selected'
probe_argv '-I/explicit/include' '-lexplicitmpi'
echo 'PASS: automatic, skipped and required MPI build decisions, without an MPI installation'

# A real compiler must accept archive filenames as linker inputs, not parse
# their binary contents as C++ after reading the probe from standard input.
read -r -a real_cxx <<< "${CXX:-c++}"
mkdir "$WORK/real path"
cat > "$WORK/real path/mpi.h" << 'HEADER'
#ifdef __cplusplus
extern "C" {
#endif
int MPI_Init(int *, char ***);
int MPI_Finalize(void);
#ifdef __cplusplus
}
#endif
HEADER
cat > "$WORK/real path/mpi.cpp" << 'SOURCE'
#include "mpi.h"
int MPI_Init(int *, char ***) { return 0; }
int MPI_Finalize(void) { return 0; }
SOURCE
"${real_cxx[@]}" -c "$WORK/real path/mpi.cpp" -o "$WORK/real path/mpi.o" || fail 'cannot compile the synthetic MPI library'
"${AR:-ar}" rcs "$WORK/real path/libmpiprobe.a" "$WORK/real path/mpi.o" || fail 'cannot archive the synthetic MPI library'
# Always use a spaced fixture path, even when TMPDIR has no spaces.
real_dir=$(shell_quote "$WORK/real path")
for libs in "$real_dir/libmpiprobe.a" "-L$real_dir -lmpiprobe" "$real_dir/no-such-library.a"; do
    query "CXX=${CXX:-c++}" "MPICC=$WORK/no-such-wrapper" "MPI_CPPFLAGS=-I$real_dir" "MPI_LIBS=$libs" \
        || fail 'real-compiler MPI query failed'
    if [[ $libs == *no-such-library.a ]]; then
        [[ -z $(selected) ]] || fail 'real probe accepted a missing library'
        skip_noted 'missing library was skipped silently'
    else
        [[ $(selected) == bwa-mem3.mpi ]] || fail "real probe rejected valid library arguments: $libs"
    fi
done
# A library found only through the build's LDFLAGS: the probe links with them,
# as the MPI target does, so it is not skipped.
query "CXX=${CXX:-c++}" "MPICC=$WORK/no-such-wrapper" "MPI_CPPFLAGS=-I$real_dir" MPI_LIBS=-lmpiprobe \
    "LDFLAGS=-L$real_dir" || fail 'real-compiler MPI query with LDFLAGS failed'
[[ $(selected) == bwa-mem3.mpi ]] || fail 'the probe ignored the library search path in LDFLAGS'
echo 'PASS: real compiler accepts absolute and -L/-l libraries (also a search path in LDFLAGS), and rejects a missing library'
