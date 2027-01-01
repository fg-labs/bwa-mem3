#!/usr/bin/env bash
# test/regression/make_clean_test_binaries.sh
#
# Regression: `make clean` removes every test binary the root Makefile builds, and
# .gitignore covers those and the ones test/Makefile builds.
#
# Was: `clean` named the binaries by hand, and six of them had been added to the
# Makefile without being added there. It now uses the lists the build rules use,
# but OTHER_TEST_BINS is still written by hand, so a binary can be left out again.
# .gitignore, also by hand, missed the standalone binaries test/Makefile builds.
#
# Nothing is built or removed. A test binary of the root Makefile is a target with
# the name of a source in test/ (test/<name>.c or test/<name>.cpp).
#
# Inputs:
#   MAKE — make binary (default: make)
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

MAKE="${MAKE:-make}"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

# Reading test/Makefile, which `make -n clean` does too, rewrites its flag stamp, and
# other flags there would rebuild the test objects: use a stamp of this script's own.
query() { # <make args...>
    if ! "$MAKE" "TEST_FLAGS_STAMP=$tmp/stamp" "$@" 2> "$tmp/err"; then
        tail -n 20 "$tmp/err" >&2
        echo "FAIL: 'make $*' failed" >&2
        return 1
    fi
}

# print-EXE runs no sub-make, so the database is the root Makefile's alone.
db="$(query -pn print-EXE)"
targets="$(sed -n 's/^\([A-Za-z0-9_][A-Za-z0-9_]*\):.*/\1/p' <<< "$db" | sort -u)"

# Only the root's own command, with its continuation lines: `clean` also runs
# test/Makefile's.
removed="$(query -n clean \
    | awk '/^rm -fr src\// { p = 1 } p { print; if (!/\\$/) p = 0 }' | tr '\n' ' ')"
if [[ -z "$removed" ]]; then
    echo "FAIL: 'make -n clean' printed no 'rm -fr src/...' command"
    exit 1
fi

checked=0
fail=0
paths=()
for name in $targets; do
    [[ -e "test/$name.c" || -e "test/$name.cpp" ]] || continue
    checked=$((checked + 1))
    paths+=("$name")
    if [[ " $removed " != *" $name "* ]]; then
        echo "FAIL: 'make clean' does not remove $name"
        fail=1
    fi
done

if ((checked == 0)); then
    echo "FAIL: found no test binaries among the root Makefile's targets"
    exit 1
fi

for list in EXE DOCTEST_BINS MEM_SYNTH_REF; do
    # The last line: a NOTE printed while reading the Makefile comes first.
    names="$(query -s -C test "print-$list" | tail -n 1)"
    if [[ -z "$names" ]]; then
        echo "FAIL: 'make -C test print-$list' printed nothing"
        exit 1
    fi
    for name in $names; do paths+=("test/$name"); done
done

# In an empty repository, so that only the file itself counts: not the user's or this
# clone's own excludes, nor whether this tree is a git checkout.
git init -q --template= "$tmp/repo"
cp .gitignore "$tmp/repo/"
for path in "${paths[@]}"; do
    if ! git -C "$tmp/repo" -c core.excludesFile=/dev/null check-ignore -q "$path"; then
        echo "FAIL: .gitignore does not cover $path"
        fail=1
    fi
done

if ((fail != 0)); then
    echo "FAIL: make_clean_test_binaries"
    exit 1
fi
echo "PASS: 'make clean' removes all $checked test binaries of the root Makefile; .gitignore covers them and those of test/Makefile"
