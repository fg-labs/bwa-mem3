#!/usr/bin/env bash
# scripts/find-llvm-profdata.sh — print the llvm-profdata that merges raw
# profiles for a given clang.
#
# One copy of the lookup, used by the Makefile's pgo-merge (pgo-use) and by
# scripts/pgo-train.sh. llvm-profdata must come from the clang that built the
# instrumented binary: an older one cannot read its raw profiles, and a newer
# one writes a profile that clang cannot read.
#
# Usage: find-llvm-profdata.sh [CXX [MAJOR]]
#
# LLVM_PROFDATA, when set, wins and is printed as given. Otherwise the first of
# these that exists and, when MAJOR is known, whose `--version` reports that
# LLVM major (one that does not is skipped and the search goes on):
#   1. the llvm-profdata CXX names (`CXX -print-prog-name=llvm-profdata`,
#      when it answers a path; clang may find it on PATH, so the path alone
#      does not prove it is this clang's); CXX is split into words, so
#      `ccache clang++` works;
#   2. the one clang++-MAJOR names, then llvm-profdata-MAJOR (MAJOR defaults
#      to the major version `CXX -dumpversion` reports);
#   3. an unversioned llvm-profdata.
# With no CXX, MAJOR is what picks it (pgo-train.sh passes the major the
# instrumented binary reports, rather than whatever clang++ is on PATH).
# Fails, naming LLVM_PROFDATA, when nothing fits.

set -euo pipefail

if (($# > 2)); then
    echo "usage: ${BASH_SOURCE[0]##*/} [CXX [MAJOR]]" >&2
    exit 2
fi
cxx=${1:-}
major=${2:-}

if [[ -n ${LLVM_PROFDATA:-} ]]; then
    printf '%s\n' "$LLVM_PROFDATA"
    exit 0
fi

# prog_next <compiler words...>: the llvm-profdata path the compiler names, or nothing.
prog_next() {
    local next
    next=$("$@" -print-prog-name=llvm-profdata 2> /dev/null || true)
    [[ $next == */* ]] && printf '%s\n' "$next"
    return 0
}

candidates=()
if [[ -n $cxx ]]; then
    read -r -a cxx_words <<< "$cxx"
    next=$(prog_next "${cxx_words[@]}")
    [[ -n $next ]] && candidates+=("$next")
    if [[ -z $major ]]; then
        major=$("${cxx_words[@]}" -dumpversion 2> /dev/null | cut -d. -f1 || true)
    fi
fi
if [[ -n $major ]]; then
    if command -v "clang++-$major" > /dev/null 2>&1; then
        next=$(prog_next "clang++-$major")
        [[ -n $next ]] && candidates+=("$next")
    fi
    candidates+=("llvm-profdata-$major")
fi

candidates+=(llvm-profdata)

skipped=()
for c in "${candidates[@]}"; do
    command -v "$c" > /dev/null 2>&1 || continue
    if [[ -z $major ]]; then
        printf '%s\n' "$c"
        exit 0
    fi
    version=$("$c" --version 2> /dev/null || true)
    found=$(sed -n 's/.*LLVM version \([0-9][0-9]*\).*/\1/p' <<< "$version" | head -n 1)
    if [[ $found == "$major" ]]; then
        printf '%s\n' "$c"
        exit 0
    fi
    skipped+=("$c is LLVM ${found:-of unknown version}")
done
if ((${#skipped[@]} > 0)); then
    msg=$(printf '%s, ' "${skipped[@]}")
    echo "find-llvm-profdata: no llvm-profdata for clang $major: ${msg%, }, not $major; set LLVM_PROFDATA" >&2
    exit 1
fi
echo "find-llvm-profdata: no llvm-profdata${major:+ for clang $major} found; set LLVM_PROFDATA" >&2
exit 1
