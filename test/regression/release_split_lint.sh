#!/usr/bin/env bash
# test/regression/release_split_lint.sh
#
# A tripwire for accidental regressions in .github/workflows/release.yml's
# resolve/tarball/publish split, not a security boundary: anyone who can merge
# a malicious release.yml can edit this lint too. It fails if:
#
#   - the workflow's top-level permissions are not `{}`;
#   - the jobs are not exactly release-please, resolve, tarball and publish, or
#     a job other than release-please and publish holds a write permission;
#   - publish uses an action other than actions/download-artifact;
#   - resolve or tarball mentions `secrets`, `github.token` or `toJSON(`, in
#     any case and with any spacing within a line, or indexes
#     the github context at all (`github['token']`, `github[expr]`) or takes
#     all of its values (`github.*`);
#   - resolve's script, run with good and bad tags, does not write exactly
#     `tag=<tag>` then `version=<version>` for a good one, or exits zero or
#     writes anything for a bad one.
#
# Jobs are read by indentation, comment and blank lines dropped. A line at
# job-header indent that is not a bare `name:` is an error, never folded into
# the previous job. $1, optional: the repository root to check.
set -euo pipefail

root="${1:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
wf="$root/.github/workflows/release.yml"
[[ -f $wf ]] || { echo "FAIL: no .github/workflows/release.yml under $root" >&2 && exit 1; }
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
failures=0
fail() { echo "FAIL: $*" >&2 && failures=$((failures + 1)); }

# One line per job header (`name`) and per job line (`name<TAB>line`).
parsed="$(mawk '
    /^jobs:[[:space:]]*$/ { in_jobs = 1; next }
    !in_jobs || /^[[:space:]]*(#|$)/ { next }
    /^[^[:space:]]/ { in_jobs = 0; next }
    /^   / && job != "" { print job "\t" $0; next }
    /^  [A-Za-z0-9_-]+:[[:space:]]*$/ { job = $1; sub(/:$/, "", job); print job; next }
    { print "FAIL: release.yml: unrecognised job header: " $0 > "/dev/stderr"; exit 1 }
' "$wf")" || exit 1
block() { mawk -F'\t' -v j="$1" '$1 == j { sub(/^[^\t]*\t/, ""); print }' <<< "$parsed"; }

if ! grep -Eq '^permissions:[[:space:]]*\{\}[[:space:]]*$' "$wf"; then
    fail "release.yml's top-level permissions must be exactly {}"
fi
names="$(grep -v $'\t' <<< "$parsed" | LC_ALL=C sort | tr '\n' ' ')"
if [[ $names != "publish release-please resolve tarball " ]]; then
    fail "release.yml's jobs must be exactly release-please, resolve, tarball and publish (got: $names)"
fi
for job in resolve tarball; do
    # A job-level key (4 spaces) opens or closes its permissions block.
    if block "$job" | mawk '/^    [^ ]/ { p = /^    permissions:/ } p && /write/ { w = 1 } END { exit !w }'; then
        fail "jobs.$job holds a write permission; only release-please and publish may"
    fi
    if bad="$(block "$job" | grep -Ei -e secrets -e 'github[[:space:]]*(\[|\.[[:space:]]*(token|\*))' \
        -e 'toJSON[[:space:]]*\(')"; then
        fail "jobs.$job mentions secrets, github.token, github[, github.* or toJSON(: $bad"
    fi
done
if bad="$(block publish | grep -E '^[[:space:]]*(-[[:space:]]+)?uses:' | tr -d "\"'" \
    | grep -Ev 'uses:[[:space:]]*actions/download-artifact@')"; then
    fail "jobs.publish may use only actions/download-artifact: $bad"
fi

# Run resolve's script as the runner would. try_resolve EVENT INPUT_TAG
# AUTO_TAG AUTO_VERSION [WANT_TAG]: no WANT_TAG means the tag must be rejected.
block resolve | mawk '/^        run: \|/ { r = 1; next } r && /^          / { print substr($0, 11); next } { r = 0 }' > "$tmp/resolve.sh"
try_resolve() {
    local rc=0
    : > "$tmp/out"
    (cd "$tmp" && env -i PATH="$PATH" GITHUB_EVENT_NAME="$1" INPUT_TAG="$2" AUTO_TAG="$3" AUTO_VERSION="$4" \
        GITHUB_OUTPUT="$tmp/out" "$BASH" --noprofile --norc -eo pipefail resolve.sh) > /dev/null 2>&1 || rc=$?
    if (($# == 4)) && { ((rc == 0)) || [[ -s $tmp/out ]]; }; then
        fail "jobs.resolve accepted a bad tag (event $1, input '$2', tag '$3', version '$4')"
    elif (($# == 5)); then
        printf 'tag=%s\nversion=%s\n' "$5" "${5#v}" > "$tmp/want"
        if ((rc != 0)) || ! cmp -s "$tmp/want" "$tmp/out"; then
            fail "jobs.resolve rejected or mis-wrote good tag $5 (exit $rc)"
        fi
    fi
}
try_resolve workflow_dispatch v1.2.3 '' '' v1.2.3
try_resolve workflow_dispatch v10.20.30-rc.1 '' '' v10.20.30-rc.1
try_resolve push '' v1.2.3 1.2.3 v1.2.3
nl=$'\n' # The dispatch cases also set release-please's outputs, which must be ignored.
for t in v0.2.0 '' "v1.2.3${nl}tag=v0.2.0" "v1.2.3${nl}" v1.2 1.2.3 refs/tags/v1.2.3; do
    try_resolve workflow_dispatch "$t" v1.2.3 1.2.3
done
try_resolve push v1.2.3 '' '' # the dispatch input on a push
try_resolve push '' v0.2.0 0.2.0
try_resolve push '' v1.2.3 1.2.4
try_resolve push '' v1.2.3 "1.2.3${nl}x"

((failures == 0)) || exit 1
echo "PASS: release.yml keeps its resolve/tarball/publish split"
