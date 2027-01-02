#!/usr/bin/env bash
# .github/scripts/pr-title.sh
#
# Check the titles that can become a CHANGELOG.md entry.
#
# release-please copies the squash commit's title into the changelog and the
# release notes as it is. The merge queue takes that title from the pull
# request, or from the commit itself when the pull request has exactly one, so
# the caller passes both in that case.
#
# A title fails when it:
#   - does not start with a Conventional Commits type this repository uses;
#   - is longer than 90 characters; or
#   - says nothing about the change, such as "fix: updates" or "docs: update
#     readme". Only a subject made up entirely of such words fails.
#
# Whether a user would understand a well-formed title is for the reviewer.
#
# Arguments: one or more titles.
# Exit status: 0 when every title passes, 1 when one fails, 2 with no title.

set -euo pipefail

# ${#title} counts characters, not bytes, only in a UTF-8 locale. Not every host
# has C.UTF-8, and setting a missing locale only warns and still succeeds, so
# try each one and keep the first that counts a two-byte character as one.
probe='é'
for candidate in C.UTF-8 en_US.UTF-8; do
    { LC_ALL=$candidate; } 2> /dev/null
    if [[ ${#probe} -eq 1 ]]; then
        break
    fi
done

readonly MAX=90
# The types in release-please-config.json's changelog-sections.
# test/regression/pr_title_selftest.sh keeps the two lists equal.
readonly TYPES='feat|fix|perf|refactor|docs|test|ci|chore|build|style'

# Words that carry no information on their own, as the whole subject.
readonly FILLER='(a|all|and|bug|bugs|code|docs|documentation|few|general|minor|misc|miscellaneous|more|other|performance|pr|readme|review|several|small|some|test|tests|the|various)'
readonly NOUN='(changes|cleanup|cleanups|comments|edits|feedback|fix|fixes|improvement|improvements|stuff|things|tweak|tweaks|update|updates|wip)'
readonly VERB='(address|apply|change|clean up|cleanup|fix|improve|make|tweak|update)'
readonly VAGUE="^(($VERB )?($FILLER )*$NOUN|$VERB ($FILLER )*$FILLER)[.!]?\$"

if [[ $# -eq 0 ]]; then
    echo "usage: pr-title.sh <title> [<title> ...]" >&2
    exit 2
fi

status=0
fail() {
    echo "FAIL: $1" >&2
    echo "      title: $2" >&2
    status=1
}

for title in "$@"; do
    if [[ ! "$title" =~ ^($TYPES)(\([^()]+\))?!?:\ (.+)$ ]]; then
        fail "must start with a type, as in 'fix(mem): ...' (types: ${TYPES//|/, })" "$title"
        continue
    fi
    subject="${BASH_REMATCH[3]}"
    if [[ ${#title} -gt $MAX ]]; then
        fail "is ${#title} characters long; the limit is $MAX" "$title"
    fi
    if [[ "$(printf '%s' "$subject" | tr '[:upper:]' '[:lower:]')" =~ $VAGUE ]]; then
        fail "does not say what changed" "$title"
    fi
done

if [[ $status -eq 0 ]]; then
    echo "PASS: $# title(s)"
fi
exit "$status"
