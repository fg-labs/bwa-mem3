#!/usr/bin/env bash
# scripts/version.sh — print the canonical version string for this build.
#
# Single source of truth: version.txt at the repo root.
#
# Without git, or when the source root is not the top level of a repository of
# its own (a release tarball, even one unpacked inside another work tree), it
# prints <base>.
# Otherwise an informational dev suffix is appended:
#   <base>              — at the tag, clean
#   <base>-dirty        — at the tag, with uncommitted changes
#   <base>-<sha>        — not at the tag, clean
#   <base>-<sha>-dirty  — not at the tag, with uncommitted changes
#
# "At the tag" means HEAD is exactly the commit pointed to by tag
# 'v<base>' or '<base>'. Manifest drift (HEAD at a different tag than
# version.txt indicates) is treated as "not at tag", so the resulting
# `-<sha>` suffix surfaces the drift visibly.

set -euo pipefail

here="$(cd "$(dirname "$0")" && pwd)"

# version.txt is the single source of truth, so a checkout that cannot supply
# it is broken rather than merely unlabelled. The old `|| echo unknown` turned
# that into a successful run printing a plausible-looking version string, which
# the Makefile then baked into the binary; fail loudly instead.
version_file="${here}/../version.txt"
if [ ! -r "$version_file" ] || [ ! -s "$version_file" ]; then
    echo "error: $version_file is missing, unreadable, or empty" >&2
    exit 1
fi
base="$(cat "$version_file")"

sha=""
dirty=""
at_target_tag=false

# Only this tree's own repository counts: git must resolve its top level to the
# source root itself (a .git directory there, or a .git file in a worktree,
# submodule or --separate-git-dir checkout). git searches upward, so without
# this a release tarball unpacked inside another work tree would take that
# tree's commit. Checking only that a .git exists is not enough: git skips an
# empty or partial .git directory and keeps searching. `-ef` compares the two
# paths by device and inode, so symlinks in either path do not matter.
#
# A GIT_DIR exported by the caller (a git hook running make, say) names a
# repository outright, skipping that search: git would then report the source
# root as its top level and the check above would pass with another tree's
# commit. Clear the repository-local variables git itself lists (GIT_DIR,
# GIT_WORK_TREE, GIT_INDEX_FILE, GIT_COMMON_DIR, ...) so discovery starts from
# the source root's own metadata. Config passed by the caller (GIT_CONFIG_*,
# e.g. a safe.directory for a checkout owned by another user) names no
# repository and is kept.
if command -v git > /dev/null 2>&1; then
    for var in $(git rev-parse --local-env-vars 2> /dev/null); do
        case "$var" in
            GIT_CONFIG*) ;;
            *) unset "$var" ;;
        esac
    done
fi
if command -v git > /dev/null 2>&1 \
    && top="$(git -C "${here}/.." rev-parse --show-toplevel 2> /dev/null)" \
    && [ "$top" -ef "${here}/.." ]; then
    if sha="$(git -C "${here}/.." rev-parse --short=7 HEAD 2> /dev/null)"; then
        if ! git -C "${here}/.." diff --quiet HEAD 2> /dev/null; then
            dirty="-dirty"
        fi
        exact="$(git -C "${here}/.." describe --exact-match --tags HEAD 2> /dev/null || true)"
        case "$exact" in
            "v$base" | "$base") at_target_tag=true ;;
        esac
    else
        sha=""
    fi
fi

if [ "$at_target_tag" = "true" ] || [ -z "$sha" ]; then
    printf '%s%s\n' "$base" "$dirty"
else
    printf '%s-%s%s\n' "$base" "$sha" "$dirty"
fi
