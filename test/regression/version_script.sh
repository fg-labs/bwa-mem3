#!/usr/bin/env bash
# test/regression/version_script.sh
#
# Regression: scripts/version.sh takes a commit (and `-dirty`) only from the
# source tree's own git metadata, never from a repository that encloses it.
#
# Was: the script appended `-<sha>[-dirty]` whenever `git -C <src>/.. rev-parse
# --git-dir` succeeded. git searches upward, so a source tree with no .git of
# its own (a release tarball) unpacked anywhere inside another work tree took
# that tree's commit, plus `-dirty` when that tree had uncommitted changes. The
# string becomes PACKAGE_VERSION and so the `@PG VN:` of every output.
#
# Each case copies the script under test and version.txt into a tree inside a
# scratch repository whose one tracked file is committed:
#
#   - no .git of its own, enclosing repository clean    -> <version>
#   - no .git of its own, enclosing repository modified -> <version>
#   - an empty .git directory, likewise                 -> <version>
#   - a .git directory holding only HEAD, likewise      -> <version>
#   - no .git, GIT_DIR (and GIT_WORK_TREE) exported
#     to name the enclosing repository                  -> <version>
#   - its own repository (.git is a directory)          -> <version>-<its sha>
#   - the same, GIT_DIR, GIT_WORK_TREE and
#     GIT_INDEX_FILE exported for the enclosing one     -> <version>-<its sha>
#   - a submodule of another repository (.git is a file) -> <version>-<its sha>
#   - its own repository, HEAD tagged v<version>        -> <version>
#   - that repository with a tracked file modified      -> <version>-dirty
#   - the same, reached through a symlink to the tree   -> <version>-dirty
#   - a --separate-git-dir repository (.git is a file)  -> <version>-<its sha>
#   - that repository with a mode-only change           -> <version>-<its sha>-dirty
#   - the same, core.fileMode=false in GIT_CONFIG_*     -> <version>-<its sha>
#   - a worktree of the enclosing one (.git is a file)  -> <version>-<sha>
#   - that worktree with a tracked file modified        -> <version>-<sha>-dirty
#   - that worktree with no git on PATH                 -> <version>
#
# git does not accept an empty or partial .git directory as a repository and
# keeps searching upward, so a check that only `.git` exists fails the third and
# fourth cases. An exported GIT_DIR skips the search altogether, so a script
# that does not clear it fails the fifth and seventh. The cases from the sixth
# on keep the suffix working where it should: a check that `.git` is a directory
# would drop it for worktrees, submodules and --separate-git-dir checkouts, and
# comparing the top level as a string to the script's own path would drop it
# when the tree is reached through a symlink (git prints the resolved path).
#
# Needs only git and bash, no binary; reports SKIP: when git is not installed.
#
# Inputs:
#   VERSION_SH — the version script under test (default: scripts/version.sh in
#                this repository), so an older copy can be shown to fail

set -Eeuo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
version_sh="${VERSION_SH:-$root/scripts/version.sh}"
version_txt="$root/version.txt"

if ! command -v git > /dev/null 2>&1; then
    echo "SKIP: git not found, scripts/version.sh not checked"
    exit 0
fi

for f in "$version_sh" "$version_txt"; do
    if [[ ! -f $f || ! -r $f ]]; then
        echo "FAIL: $f is not a readable file" >&2
        exit 1
    fi
done
base="$(cat "$version_txt")"

# The scratch repositories must not see the caller's repository or git setup:
# a GIT_DIR or GIT_WORK_TREE exported by a hook would point every command below
# at another repository, and a GIT_OBJECT_DIRECTORY would put the scratch
# commits' objects where scripts/version.sh, which clears it, cannot find them.
# So clear every repository-local variable git lists, as that script does, and
# the config a calling git passes down (-c, GIT_CONFIG_COUNT), which is on the
# same list.
local_vars="$(git rev-parse --local-env-vars)" || {
    echo "FAIL: git rev-parse --local-env-vars failed" >&2
    exit 1
}
for var in $local_vars; do
    unset "$var"
done
# Not on that list: a ceiling would stop the search for the enclosing
# repository, a protocol allow-list or a ref namespace would break the local
# submodule clone below, and a template's info/exclude or hooks would apply to
# every scratch repository.
unset GIT_CEILING_DIRECTORIES GIT_ALLOW_PROTOCOL GIT_NAMESPACE GIT_TEMPLATE_DIR
# A global hooks path, signing key or template could make the scratch commits
# fail or differ.
export GIT_CONFIG_NOSYSTEM=1
export GIT_CONFIG_GLOBAL=/dev/null

scratch="$(mktemp -d -t bwamem3-version-script-XXXXXX)" || {
    echo "FAIL: could not create a scratch directory" >&2
    exit 1
}
trap 'rm -rf "$scratch"' EXIT
# A setup step that fails (git init, commit, worktree add) would otherwise end
# the run under set -e with git's own message and no FAIL: line.
trap 'echo "FAIL: setup command on line $LINENO failed" >&2' ERR

git_t() {
    git -c user.name=version-test -c user.email=version-test@example.invalid \
        -c commit.gpgsign=false -c init.defaultBranch=main \
        -c core.hooksPath=/dev/null "$@"
}

# Copy the script under test and version.txt into a source tree at $1.
stage() {
    mkdir -p "$1/scripts"
    cp "$version_sh" "$1/scripts/version.sh"
    cp "$version_txt" "$1/version.txt"
}

failures=0

# expect <description> <tree> <expected output> [PATH for the script]
expect() {
    local got
    if ! got="$(PATH="${4:-$PATH}" "$BASH" "$2/scripts/version.sh")"; then
        echo "FAIL: version.sh $1 exited nonzero" >&2
        failures=1
        return
    fi
    if [[ $got != "$3" ]]; then
        echo "FAIL: version.sh $1 printed '$got', expected '$3'" >&2
        failures=1
    else
        echo "ok: version.sh $1 printed '$got'"
    fi
}

outer="$scratch/outer"
git_t init -q "$outer"
echo one > "$outer/tracked.txt"
git_t -C "$outer" add tracked.txt
git_t -C "$outer" commit -q -m outer
outer_sha="$(git -C "$outer" rev-parse --short=7 HEAD)"

stage "$outer/tarball"

# The bare-version cases below mean something only if git, left to itself,
# finds the enclosing repository from inside the tree. `-ef` compares by inode,
# since git prints symlink-resolved paths (/private/var for /var on macOS).
if ! top="$(git -C "$outer/tarball" rev-parse --show-toplevel)" || [[ ! $top -ef $outer ]]; then
    echo "FAIL: git does not find the enclosing repository from $outer/tarball (got '${top:-}'), so the cases below would test nothing" >&2
    exit 1
fi

expect "in a tree with no .git inside a clean repository" "$outer/tarball" "$base"

echo two > "$outer/tracked.txt"
expect "in a tree with no .git inside a modified repository" "$outer/tarball" "$base"

# A GIT_DIR exported by the caller (a git hook running make, say) names a
# repository outright, so git reports the tree as its top level without
# searching: the -ef check alone would then take the enclosing commit.
GIT_DIR="$outer/.git" expect "in a tree with no .git with GIT_DIR naming the enclosing repository" \
    "$outer/tarball" "$base"
GIT_DIR="$outer/.git" GIT_WORK_TREE="$outer/tarball" expect \
    "in a tree with no .git with GIT_DIR and GIT_WORK_TREE set to the enclosing repository and the tree" \
    "$outer/tarball" "$base"

stage "$outer/emptygit"
mkdir "$outer/emptygit/.git"
expect "in a tree with an empty .git directory inside a modified repository" "$outer/emptygit" "$base"

stage "$outer/partialgit"
mkdir "$outer/partialgit/.git"
echo "ref: refs/heads/main" > "$outer/partialgit/.git/HEAD"
expect "in a tree whose .git directory holds only HEAD inside a modified repository" "$outer/partialgit" "$base"

nested="$outer/nested"
stage "$nested"
echo one > "$nested/tracked.txt"
git_t init -q "$nested"
git_t -C "$nested" add scripts/version.sh version.txt tracked.txt
git_t -C "$nested" commit -q -m nested
nested_sha="$(git -C "$nested" rev-parse --short=7 HEAD)"
expect "in a repository of its own inside another" "$nested" "$base-$nested_sha"
GIT_DIR="$outer/.git" GIT_WORK_TREE="$nested" GIT_INDEX_FILE="$outer/.git/index" expect \
    "in a repository of its own with GIT_DIR, GIT_WORK_TREE and GIT_INDEX_FILE naming the enclosing one" \
    "$nested" "$base-$nested_sha"

# A submodule's .git is a file pointing into the superproject's .git/modules.
# Cloning from a local path needs protocol.file.allow on current git.
super="$scratch/super"
git_t init -q "$super"
git_t -C "$super" -c protocol.file.allow=always submodule add -q "$nested" sub
expect "in a submodule (.git is a file)" "$super/sub" "$base-$nested_sha"

git_t -C "$nested" tag "v$base"
expect "in a repository of its own at tag v$base" "$nested" "$base"

echo two > "$nested/tracked.txt"
expect "in a repository of its own at tag v$base with a tracked file modified" "$nested" "$base-dirty"

# git prints the symlink-resolved top level, the script's own path keeps the
# link: the two must still be recognised as the same directory.
ln -s "$nested" "$scratch/nested-link"
expect "through a symlink to a repository of its own" "$scratch/nested-link" "$base-dirty"

separate="$outer/separate"
git_t init -q --separate-git-dir "$scratch/separate.git" "$separate"
stage "$separate"
git_t -C "$separate" add scripts/version.sh version.txt
git_t -C "$separate" commit -q -m separate
separate_sha="$(git -C "$separate" rev-parse --short=7 HEAD)"
expect "in a --separate-git-dir repository (.git is a file)" "$separate" "$base-$separate_sha"

# Clearing the repository variables must keep config the caller passes through
# the environment: with core.fileMode=false a mode-only change is not a
# modification, without it the tree is dirty.
# git init records whether the filesystem keeps the executable bit; where it does
# not, git sees no mode change and neither check means anything.
if [[ $(git -C "$separate" config --bool core.fileMode) == true ]]; then
    chmod +x "$separate/version.txt"
    expect "in a repository of its own with a mode-only change" "$separate" "$base-$separate_sha-dirty"
    GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=core.fileMode GIT_CONFIG_VALUE_0=false expect \
        "in a repository of its own with a mode-only change and core.fileMode=false passed in GIT_CONFIG_*" \
        "$separate" "$base-$separate_sha"
    chmod -x "$separate/version.txt"
else
    echo "SKIP: the two mode-only checks: the scratch filesystem does not keep the executable bit"
fi

worktree="$scratch/worktree"
git_t -C "$outer" worktree add -q --detach "$worktree"
stage "$worktree"
expect "in a worktree (.git is a file)" "$worktree" "$base-$outer_sha"

echo three > "$worktree/tracked.txt"
expect "in a worktree with a tracked file modified" "$worktree" "$base-$outer_sha-dirty"

# Without git the script must still print the bare version. It needs only bash
# (run by absolute path), dirname and cat, so give it a PATH holding just those.
nogit_bin="$scratch/nogit-bin"
mkdir "$nogit_bin"
for tool in dirname cat; do
    ln -s "$(command -v "$tool")" "$nogit_bin/$tool"
done
expect "in a modified worktree with no git on PATH" "$worktree" "$base" "$nogit_bin"

if ((failures)); then
    exit 1
fi
echo "PASS: version.sh takes a commit only from the repository rooted at the source tree"
