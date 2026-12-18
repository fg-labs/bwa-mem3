#!/usr/bin/env bash
# test/regression/ci_depth_selftest.sh
#
# Regression: .github/scripts/ci-depth.sh still picks the right depth.
#
# A wrong `light` is silent: the PR goes green with the MSan padded-lane gate
# skipped and the rescue sweeps reduced, and nothing says the deep checks never
# ran. So this builds scratch repositories whose HEAD is a two-parent merge
# commit, the shape actions/checkout gives a pull_request run, and checks the
# `depth=` line the script writes to GITHUB_OUTPUT for each one. The depth
# alone is not enough: the script also answers `full` whenever it cannot tell,
# so a fixture that came out wrong (no merge commit, nothing changed) would
# pass every `full` case. Each case therefore also pins the line the script
# prints for the branch it means to exercise: the matched path for a kernel
# change, the reason for the rest. Needs only git; builds and indexes nothing.
#
# Input:
#   $1  optional path to the ci-depth.sh to check; defaults to this
#       repository's copy.

set -euo pipefail

command -v git > /dev/null 2>&1 || {
    echo "SKIP: git not on PATH (the self-test builds scratch repositories with it)"
    exit 0
}

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
script="${1:-$root/.github/scripts/ci-depth.sh}"
case "$script" in
    /*) ;;
    *) script="$PWD/$script" ;;
esac
[[ -f $script ]] || {
    echo "FAIL: no ci-depth.sh at $script" >&2
    exit 1
}

work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
# errexit stops on a failed fixture step; say so rather than exit silently.
# errtrace carries the trap into make_pr, where the fixture steps run.
set -E
trap 'echo "FAIL: ci_depth_selftest: a setup step failed (its error is above)" >&2' ERR

# Keep the caller's git configuration (signing, hooks, default branch) out of
# the fixtures and out of the script under test, and its repository too: run
# from a git hook, GIT_DIR and friends would point every command below at the
# caller's repository instead of the scratch one.
while IFS= read -r v; do
    unset "$v"
done < <(git rev-parse --local-env-vars)
export GIT_CONFIG_GLOBAL=/dev/null GIT_CONFIG_NOSYSTEM=1
g() { git -c user.name=selftest -c user.email=selftest@example.invalid "$@"; }

old_sha=1111111111111111111111111111111111111111
new_sha=2222222222222222222222222222222222222222
gitmodules='[submodule "ext/sse2neon"]\n\tpath = ext/sse2neon\n\turl = https://example.invalid/sse2neon.git\n'

failures=0

# Run the script in the repository at $1 with event $2. It leaves the depth it
# wrote to GITHUB_OUTPUT in $1.out and what it printed in $1.log. GITHUB_ENV is
# cleared so a run inside a CI job cannot leak CI_DEPTH into that job's later
# steps.
run_depth() { # <dir> <event>
    : > "$1.out"
    (cd "$1" && EVENT_NAME="$2" GITHUB_ENV='' GITHUB_OUTPUT="$1.out" bash "$script" > "$1.log" 2>&1) || true
}

# The case passes when the script wrote exactly `depth=<expected>` and printed
# a line containing <why>, the line of the branch the case exercises.
check() { # <description> <dir> <expected> <why>
    local got
    got="$(sed -n 's/^depth=//p' "$2.out")"
    if [[ $got != "$3" ]]; then
        echo "FAIL: $1: expected ${3}, got ${got:-no depth}" >&2
    elif ! grep -qF -- "$4" "$2.log"; then
        echo "FAIL: $1: $3, but the script never printed '$4'" >&2
    else
        return 0
    fi
    sed 's/^/  | /' "$2.log" >&2
    failures=$((failures + 1))
}

# A base commit with a few sources and the sse2neon gitlink, then a PR branch
# changed by `change`, merged back with --no-ff so HEAD's first parent is the
# base, as in refs/pull/<N>/merge. Called as a plain command, never in a
# command substitution (which would not inherit errexit), so a git step that
# fails stops the self-test instead of leaving a fixture without its change.
make_pr() { # <name> <change>
    local dir="$work/$1"
    mkdir -p "$dir/src"
    g -C "$dir" init -q
    g -C "$dir" checkout -q -b base
    printf 'a\n' > "$dir/src/bwa.cpp"
    printf 'a\n' > "$dir/src/bwa_sparse_buf.h"
    printf 'a\n' > "$dir/src/bwa_sparse_buf.cpp"
    printf '%b' "$gitmodules" > "$dir/.gitmodules"
    g -C "$dir" add src .gitmodules
    g -C "$dir" update-index --add --cacheinfo "160000,$old_sha,ext/sse2neon"
    g -C "$dir" commit -q -m base
    g -C "$dir" checkout -q -b pr
    case "$2" in
        sse2neon) g -C "$dir" update-index --cacheinfo "160000,$new_sha,ext/sse2neon" ;;
        sse2neon_ignored)
            printf '%b\tignore = all\n' "$gitmodules" > "$dir/.gitmodules"
            g -C "$dir" add .gitmodules
            g -C "$dir" update-index --cacheinfo "160000,$new_sha,ext/sse2neon"
            ;;
        *)
            printf 'b\n' > "$dir/$2"
            g -C "$dir" add "$2"
            ;;
    esac
    g -C "$dir" commit -q -m change
    g -C "$dir" checkout -q base
    g -C "$dir" merge -q --no-ff --no-edit pr > /dev/null
}

make_pr sse2neon sse2neon
run_depth "$work/sse2neon" pull_request
check "sse2neon gitlink bump" "$work/sse2neon" full "  ext/sse2neon"

make_pr sse2neon_ignored sse2neon_ignored
run_depth "$work/sse2neon_ignored" pull_request
check "sse2neon gitlink bump under ignore = all" "$work/sse2neon_ignored" full "  ext/sse2neon"

make_pr sparse_h src/bwa_sparse_buf.h
run_depth "$work/sparse_h" pull_request
check "src/bwa_sparse_buf.h" "$work/sparse_h" full "  src/bwa_sparse_buf.h"

make_pr sparse_cpp src/bwa_sparse_buf.cpp
run_depth "$work/sparse_cpp" pull_request
check "src/bwa_sparse_buf.cpp" "$work/sparse_cpp" full "  src/bwa_sparse_buf.cpp"

make_pr control src/bwa.cpp
run_depth "$work/control" pull_request
check "src/bwa.cpp (not a kernel path)" "$work/control" light \
    "CI depth: light (pull request changes 1 file(s)"

# The fail-safe paths: the merge queue, and a HEAD that is not a merge commit.
run_depth "$work/control" merge_group
check "merge_group event" "$work/control" full "CI depth: full (merge queue"
g -C "$work/control" checkout -q pr
run_depth "$work/control" pull_request
check "single-parent HEAD" "$work/control" full "CI depth: full (HEAD has 1 parents"

if [[ $failures -gt 0 ]]; then
    echo "FAIL: ci_depth_selftest ($failures case(s) gave the wrong depth, or the right one for the wrong reason)" >&2
    exit 1
fi
echo "PASS: ci_depth_selftest (7 cases: submodule bump, with and without ignore = all; both allocator files; a light control; merge_group; a single-parent HEAD)"
