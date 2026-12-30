#!/usr/bin/env bash
# test/regression/make_clean_test_binaries.sh
#
# Regression: `make clean` removes every test binary the root Makefile builds.
#
# Was: `clean` named the binaries by hand, and six of them had been added to the
# Makefile without being added there. It now uses the lists the build rules use,
# but OTHER_TEST_BINS is still written by hand, so a binary can be left out again.
#
# Dry runs only: nothing is built or removed. A test binary is a root target with
# the name of a source in test/ (test/<name>.c or test/<name>.cpp).
#
# Inputs:
#   MAKE — make binary (default: make)
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

MAKE="${MAKE:-make}"

# print-EXE runs no sub-make, so the database is the root Makefile's alone.
db="$("$MAKE" -pn print-EXE 2> /dev/null)"
targets="$(sed -n 's/^\([A-Za-z0-9_][A-Za-z0-9_]*\):.*/\1/p' <<< "$db" | sort -u)"

# Only the root's own command, with its continuation lines: `clean` also runs
# test/Makefile's.
removed="$("$MAKE" -n clean 2> /dev/null \
    | awk '/^rm -fr src\// { p = 1 } p { print; if (!/\\$/) p = 0 }' | tr '\n' ' ')"
if [[ -z "$removed" ]]; then
    echo "FAIL: 'make -n clean' printed no 'rm -fr src/...' command"
    exit 1
fi

checked=0
fail=0
for name in $targets; do
    [[ -e "test/$name.c" || -e "test/$name.cpp" ]] || continue
    checked=$((checked + 1))
    if [[ " $removed " != *" $name "* ]]; then
        echo "FAIL: 'make clean' does not remove $name"
        fail=1
    fi
done

if ((checked == 0)); then
    echo "FAIL: found no test binaries among the root Makefile's targets"
    exit 1
fi
if ((fail != 0)); then
    echo "FAIL: make_clean_test_binaries"
    exit 1
fi
echo "PASS: 'make clean' removes all $checked test binaries of the root Makefile"
