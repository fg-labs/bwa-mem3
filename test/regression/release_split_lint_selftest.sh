#!/usr/bin/env bash
# test/regression/release_split_lint_selftest.sh
#
# Regression: release_split_lint.sh still rejects a release workflow that
# breaks each of its checks, each for its own reason, and still accepts the
# real one. A lint whose extraction stopped finding anything would also print
# PASS, so the PASS only means something while these fixtures are rejected.
# The fixtures are the real release.yml with one edit each; `$tag` and
# `${{ ... }}` in single quotes are workflow text, meant literally.
# shellcheck disable=SC2016
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

lint="$PWD/test/regression/release_split_lint.sh"
real="$(cat .github/workflows/release.yml)"
fixture_root="$(mktemp -d)"
trap 'rm -rf "$fixture_root"' EXIT
failures=0

# Replace the first occurrence of $2 in $1 with $3; fail loudly if $2 is not
# there, so a fixture that no longer applies cannot pass by accident. Prefix
# and suffix removal, not ${text/old/new}: bash 3.2 keeps quotes around the
# replacement as literal text.
mutate() {
    local text="$1" old="$2" new="$3"
    if [[ $text != *"$old"* ]]; then
        echo "FAIL: selftest fixture edit did not apply: '$old' not found" >&2
        exit 1
    fi
    printf '%s%s%s' "${text%%"$old"*}" "$new" "${text#*"$old"}"
}

# check DESCRIPTION EXPECTED WORKFLOW [REASON]: run the lint over a tree whose
# release.yml is WORKFLOW (none if empty). EXPECTED is PASS (exit 0) or FLAG
# (exit 1 with REASON in the output, so a rejection for another reason fails).
check() {
    local description="$1" expected="$2" dir="$fixture_root/case" rc=0 out got
    rm -rf "$dir"
    mkdir -p "$dir/.github/workflows"
    [[ -z $3 ]] || printf '%s\n' "$3" > "$dir/.github/workflows/release.yml"
    out="$("$lint" "$dir" 2>&1)" || rc=$?
    case "$rc" in
        0) got=PASS ;;
        1) got=FLAG ;;
        *) got="exit $rc" ;;
    esac
    if [[ $got != "$expected" ]]; then
        echo "FAIL: $description: expected $expected, got $got: $out" >&2
        failures=$((failures + 1))
    elif [[ $expected == FLAG && $out != *"$4"* ]]; then
        echo "FAIL: $description: rejected, but not for '$4': $out" >&2
        failures=$((failures + 1))
    fi
}

header_bad="unrecognised job header"
check "the real release.yml" PASS "$real"
check "no release.yml" FLAG '' "no .github/workflows/release.yml under"
check "top-level permissions grant write-all" FLAG \
    "$(mutate "$real" $'\npermissions: {}\n' $'\npermissions: write-all\n')" "top-level permissions must be exactly {}"
check "a job header with a trailing comment" FLAG \
    "$(mutate "$real" $'\n  resolve:\n' $'\n  resolve: # the tag\n')" "$header_bad:   resolve: # the tag"
check "a quoted job header" FLAG \
    "$(mutate "$real" $'\n  tarball:\n' $'\n  "tarball":\n')" "$header_bad:   \"tarball\":"
check "a job renamed" FLAG \
    "$(mutate "$real" $'\n  tarball:\n' $'\n  build:\n')" "jobs must be exactly release-please, resolve, tarball and publish"
check "tarball holds contents: write" FLAG \
    "$(mutate "$real" '      contents: read' '      contents: write')" "jobs.tarball holds a write permission"
check "publish checks out the repository" FLAG \
    "$(mutate "$real" '      - name: Download the built assets' '      - uses: "actions/checkout@v4"
      - name: Download the built assets')" "jobs.publish may use only actions/download-artifact: "
# Spellings of a secret or token reference that GitHub accepts: names are
# case-insensitive, a property can be a bracket index, and spaces are allowed.
for ref in 'secrets.SOME_KEY' 'SECRETS.SOME_KEY' "secrets['SOME_KEY']" "Secrets [ 'SOME_KEY' ]" \
    'github.token' 'GitHub.Token' 'github . token' "github['token']" "GITHUB [ 'TOKEN' ]" \
    "github[format('{0}ken', 'to')]" "join(github.*, ',')" \
    'toJSON(github)' 'tojson(github)' 'toJSON (github)'; do
    check "resolve reads \${{ $ref }}" FLAG \
        "$(mutate "$real" '          INPUT_TAG: ${{ inputs.tag }}' '          INPUT_TAG: ${{ inputs.tag }}
          KEY: ${{ '"$ref"' }}')" \
        "jobs.resolve mentions secrets, github.token, github[, github.* or toJSON(:           KEY: \${{ $ref }}"
    check "tarball reads \${{ $ref }}" FLAG \
        "$(mutate "$real" '          EXPECTED: ${{ needs.resolve.outputs.version }}' '          EXPECTED: ${{ needs.resolve.outputs.version }}
          KEY: ${{ '"$ref"' }}')" \
        "jobs.tarball mentions secrets, github.token, github[, github.* or toJSON(:           KEY: \${{ $ref }}"
done
check "resolve reads other github properties" PASS \
    "$(mutate "$real" '          INPUT_TAG: ${{ inputs.tag }}' '          INPUT_TAG: ${{ inputs.tag }}
          REF: ${{ github.ref_name }}')"
check "resolve drops the v0.2.0 guard" FLAG \
    "$(mutate "$real" 'if [ "$tag" = "v0.2.0" ]; then' 'if false; then')" "jobs.resolve accepted a bad tag"
check "resolve writes the wrong version" FLAG \
    "$(mutate "$real" 'echo "version=${version}"' 'echo "version=v${version}"')" "jobs.resolve rejected or mis-wrote good tag"

if ((failures > 0)); then
    exit 1
fi
echo "PASS: release_split_lint.sh accepts and rejects every fixture as expected"
