#!/usr/bin/env bash
# test/regression/pr_title_selftest.sh
#
# Regression: .github/scripts/pr-title.sh still rejects the titles it should,
# and only those.
#
# A check that wrongly passes lets an empty changelog entry through, and one
# that wrongly fails blocks a good pull request, so both sides are tested. Each
# failing case also pins the reason, so a title cannot fail for the wrong one.
# The last part checks that the types the script accepts are the ones
# release-please has a changelog section for.
#
# Needs only python3 (standard library), to read release-please-config.json;
# builds and indexes nothing.
#
# Input:
#   $1  optional path to the pr-title.sh to check; defaults to this
#       repository's copy.

set -euo pipefail

command -v python3 > /dev/null 2>&1 || {
    echo "SKIP: python3 not on PATH (the self-test reads release-please-config.json with it)"
    exit 0
}

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
script="${1:-$root/.github/scripts/pr-title.sh}"
if [[ ! -f "$script" ]]; then
    echo "FAIL: no pr-title.sh at $script" >&2
    exit 1
fi

failures=0
cases=0

# passes <title>...: the script accepts these titles.
passes() {
    cases=$((cases + 1))
    local out
    if ! out="$(bash "$script" "$@" 2>&1)"; then
        echo "FAIL: should pass: $*" >&2
        printf '%s\n' "$out" >&2
        failures=$((failures + 1))
    fi
}

# fails <reason> <title>...: the script exits 1 and gives <reason>.
fails() {
    cases=$((cases + 1))
    local reason="$1" out rc=0
    shift
    out="$(bash "$script" "$@" 2>&1)" || rc=$?
    if [[ $rc -ne 1 || "$out" != *"$reason"* ]]; then
        echo "FAIL: should exit 1 with '$reason' (exit $rc): $*" >&2
        printf '%s\n' "$out" >&2
        failures=$((failures + 1))
    fi
}

at_limit="fix: $(printf 'x%.0s' {1..85})" # 90 characters
type='must start with a type'
long='the limit is 90'
vague='does not say what changed'

# shellcheck disable=SC2016  # the backticks are Markdown in a title
passes 'fix(mem): keep `RG` when `-R` holds a tab'
passes 'perf(index)!: stop building .0123 by default'
passes 'docs(readme): update performance tables for v0.19.0'
# shellcheck disable=SC2016  # the backticks are Markdown in a title
passes 'fix: update the `XA` cap for ALT hits'
passes 'test: fix the chr22 fixture path'
passes 'chore(main): release 0.20.0'
passes "$at_limit"
# 90 characters but more bytes: the limit is in characters.
passes "${at_limit%xx}é→"
# The same when the caller's locale is not UTF-8, and a description that only
# starts with filler words.
LC_ALL=C passes "${at_limit%xx}é→"
passes 'fix: fix bugs in paired-read output'
# The same on a host without C.UTF-8, where the script has to fall back.
# The list is read first: with pipefail, `grep -q` closing the pipe early would
# look like a missing locale and skip the case.
locales="$(locale -a 2> /dev/null || true)"
if grep -qiE '^en_US\.utf-?8$' <<< "$locales"; then
    no_c_utf8="$(mktemp)"
    trap 'rm -f "$no_c_utf8"' EXIT
    sed 's/C\.UTF-8/xx_XX.UTF-8/g' "$script" > "$no_c_utf8"
    given="$script"
    script="$no_c_utf8"
    LC_ALL=C passes "${at_limit%xx}é→"
    script="$given"
fi

fails "$type" 'Update the README'
fails "$type" 'feature: add a flag'
fails "$type" 'Fix: keep the read group'
fails "$type" 'fix(mem) keep the read group'
fails "$type" 'fix:keep the read group'
fails "$type" 'fix: '
fails "$long" "${at_limit}x"
fails "$vague" 'fix: updates'
fails "$vague" 'fix: fix bugs'
fails "$vague" 'perf: performance improvements'
fails "$vague" 'chore: misc cleanup'
fails "$vague" 'fix: Various bug fixes'
fails "$vague" 'docs: update the readme'
fails "$vague" 'refactor: clean up code'
fails "$vague" 'fix: address review comments'
# Every title is checked, whichever one is wrong.
fails "$vague" 'fix: updates' 'fix: keep the read group'
fails "$vague" 'fix: keep the read group' 'fix: updates'

cases=$((cases + 1))
rc=0
bash "$script" > /dev/null 2>&1 || rc=$?
if [[ $rc -ne 2 ]]; then
    echo "FAIL: no title should exit 2, not $rc" >&2
    failures=$((failures + 1))
fi

cases=$((cases + 1))
want="$(
    python3 - "$root/release-please-config.json" << 'PY'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as handle:
    sections = json.load(handle)["changelog-sections"]
print("|".join(sorted(section["type"] for section in sections)))
PY
)"
have="$(sed -n "s/^readonly TYPES='\(.*\)'\$/\1/p" "$script" | tr '|' '\n' | LC_ALL=C sort | paste -sd '|' -)"
if [[ "$have" != "$want" ]]; then
    echo "FAIL: pr-title.sh accepts '$have' but release-please-config.json lists '$want'" >&2
    failures=$((failures + 1))
fi

if [[ $failures -gt 0 ]]; then
    echo "FAIL: pr_title_selftest ($failures of $cases cases failed)" >&2
    exit 1
fi
echo "PASS: pr_title_selftest ($cases cases)"
