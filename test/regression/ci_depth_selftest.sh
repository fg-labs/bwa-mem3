#!/usr/bin/env bash
# test/regression/ci_depth_selftest.sh
#
# Regression: .github/scripts/ci-depth.sh still picks the right depth, and the
# workflows still skip exactly the jobs they mean to.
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
# change, the reason for the rest.
#
# Which jobs run at all is decided by their `if:` conditions, which cannot call
# the script: a job would have to wait for ci-depth first, in the merge queue
# too. A wrong condition is as silent as a wrong depth, so the last part of this
# test evaluates every ci.yml job's condition for each kind of run, and checks
# that the jobs skipped are the ones expected and that every required check
# still reports. A stacked pull request must leave exactly the three variant
# rows unreported: they are what blocks it once it is retargeted to main, until a
# run has seen the new base. It also checks that release-pr-rows lists the build matrices'
# rows, that pgo-check runs on a release merge group, and that only pull_request
# runs can be cancelled.
#
# Needs only git and python3 (standard library); builds and indexes nothing.
#
# Input:
#   $1  optional path to the ci-depth.sh the depth cases check; defaults to
#       this repository's copy. The workflow checks always read this
#       repository's workflows.

set -euo pipefail

command -v git > /dev/null 2>&1 || {
    echo "SKIP: git not on PATH (the self-test builds scratch repositories with it)"
    exit 0
}
command -v python3 > /dev/null 2>&1 || {
    echo "SKIP: python3 not on PATH (the self-test evaluates the workflow conditions with it)"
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

make_pr common_mk common.mk
run_depth "$work/common_mk" pull_request
check "common.mk" "$work/common_mk" full "  common.mk"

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

# The workflow checks. There is no YAML module to rely on, so ci.yml is read by
# its fixed indentation, and a job written in a form this does not know is
# reported as a failure rather than guessed at.
python3 - "$root" << 'EOF' || failures=$((failures + 1))
import re
import sys
from pathlib import Path


def read(flow):
    """A workflow's text without its blank and comment-only lines."""
    lines = (Path(sys.argv[1]) / f".github/workflows/{flow}.yml").read_text(encoding="utf-8").splitlines()
    return "".join(f"{line}\n" for line in lines if not re.match(r"\s*(#|$)", line))


flows = {flow: read(flow) for flow in ("ci", "docs", "proto-neon-kswv")}
bad = []

# main's required checks, as in the repository ruleset.
VARIANT_ROWS = {
    "Linux x86_64 AVX2 (no-mimalloc)",
    "Linux x86_64 single-binary (mimalloc)",
    "Linux x86_64 AVX2 (gcc compat)",
}
REQUIRED = VARIANT_ROWS | {
    "Linux x86_64 AVX2 (mimalloc)",
    "Linux ARM64 (mimalloc)",
    "NDEBUG gate lint (src/)",
    "Opt-in debug macro list (ci.yml <-> src/)",
    "Shell lint (shellcheck + shfmt)",
    "Regression scripts are run by CI",
    "Regression README contract (README <-> test/regression/)",
    "Coverage (Linux AVX2, gcov → Codecov)",
    "Profiling build (STAGE_PROF=1)",
    "Linux x86_64 AVX2 (mimalloc) — regressions",
    "Rebuild variants (debug macros, SIMD floor, ASAN, TSan)",
    "MSan padded-lane gate (banded-SW)",
}


def evaluate(expr, ctx):
    """Evaluate a GitHub expression; raise on any name not modelled here."""
    names = {
        "startsWith": lambda s, prefix: s.lower().startswith(prefix.lower()),
        "format": lambda f, *a: f.format(*a),
        "cancelled": lambda: False,
        "always": lambda: True,
        "true": True,
    }

    def context(m):
        names[m.group().replace(".", "_").replace("-", "_")] = ctx[m.group()]
        return m.group().replace(".", "_").replace("-", "_")

    parts = re.split(r"('[^']*')", re.sub(r"^\s*\$\{\{(.*)\}\}\s*$", r"\1", expr, flags=re.S))
    for i in range(0, len(parts), 2):  # outside string literals
        p = re.sub(r"\b\w+(\.[\w-]+)+", context, parts[i])
        parts[i] = re.sub(r"!(?!=)", " not ", p.replace("&&", " and ").replace("||", " or "))
    code = compile(" ".join("".join(parts).split()), "if", "eval")
    unknown = set(code.co_names) - set(names)
    if unknown:
        raise ValueError(f"unknown name {unknown}")
    return eval(code, {"__builtins__": {}}, names)


def keys(text, indent):
    """Split a mapping at this indentation into {key: (value, nested lines)}."""
    parts = re.split(rf"^ {{{indent}}}(?! )(.*)\n", text, flags=re.M)
    found = {}
    for line, nested in zip(parts[1::2], parts[2::2]):
        m = re.fullmatch(r"([\w-]+):(?: (.*))?", line)
        if not m or m.group(1) in found:
            raise ValueError(f"cannot read the line '{line}'")
        found[m.group(1)] = (m.group(2) or "", nested)
    return found


anchors = {}


def condition(job):
    """The `if:` of a job or step, with an alias resolved."""
    if "if" not in job:
        return "true"
    value, nested = job["if"]
    anchor, value = re.fullmatch(r"(?:&(\w+) )?(.*)", value).groups()
    if (value == ">-") != bool(nested) or re.match(r"[|>\"']", value.replace(">-", "")) or " #" in value:
        raise ValueError("cannot read this form of `if:`; use one line or `>-`")
    expr = nested or (anchors[value[1:]] if value.startswith("*") else value)
    if anchor:
        anchors[anchor] = expr
    return expr


def read_job(text):
    """A job's (name, condition, matrix row names)."""
    job = keys(text, 4)
    cond, name, rows = condition(job), job["name"][0], []
    if "needs" in job and "!cancelled()" not in cond and "always()" not in cond:
        raise ValueError("`needs:` without `!cancelled()` or `always()`: it is skipped when that job is")
    if "concurrency" in job:
        raise ValueError("job-level concurrency is not checked here")
    if name == "${{ matrix.name }}":
        matrix = job["strategy"][1]
        rows = [a or b for a, b in re.findall(r'^            name: "(.*)"$|^          - "(.*)"$', matrix, re.M)]
        if not rows or len(rows) != len(re.findall(r"^          - ", matrix, re.M)):
            raise ValueError('cannot read every matrix row\'s name; write it as `name: "..."`, not first')
    evaluate(cond, pr())
    return name, cond, rows


# Each kind of run: its context, and the jobs it is meant to skip.
REPO = "o/r"


def run(event, **more):
    ctx = {
        "github.event_name": event,
        "github.repository": REPO,
        "github.run_id": 99,
        "github.base_ref": "",
        "github.head_ref": "",
        "github.event.pull_request.head.repo.full_name": "",
        "github.event.pull_request.number": "",
        "needs.ci-depth.outputs.depth": "full",
    }
    return {**ctx, **more}


def pr(base="main", head="feat/x", repo=REPO, depth="full"):
    more = {
        "github.base_ref": base,
        "github.head_ref": head,
        "github.event.pull_request.head.repo.full_name": repo,
        "github.event.pull_request.number": 7,
        "needs.ci-depth.outputs.depth": depth,
    }
    return run("pull_request", **more)


jobs, bodies = {}, {}
parts = re.split(r"^  (?! )(.*)\n", flows["ci"].split("\njobs:\n", 1)[1], flags=re.M)
for line, body in zip(parts[1::2], parts[2::2]):
    try:
        job = line.removesuffix(":")
        if not re.fullmatch(r"[\w-]+", job):
            raise ValueError("cannot read this job key")
        jobs[job] = read_job(body)
        bodies[job] = body
    except Exception as e:
        bad.append(f"ci.yml: job '{line}': {type(e).__name__}: {e}")

RELEASE = "release-please--branches--main--components--x"
NORMAL = {"warm-caches", "release-pr-rows"}
MSAN = {"msan-padded-lane-gate"}
STACKED = NORMAL | MSAN | {"build-variant-rows", "coverage", "rebuild-variants", "profiling-build"}
kinds = {
    "push": (run("push"), set(jobs) - {"warm-caches", "coverage"}),
    "merge queue": (run("merge_group"), NORMAL),
    "pull request, full": (pr(), NORMAL),
    "pull request, light": (pr(depth="light"), NORMAL | MSAN),
    "pull request to devel-aln": (pr(base="devel-aln"), NORMAL),
    "fork pull request": (pr(repo="fork/r"), NORMAL),
    # ci-depth is skipped too, so its output is empty.
    "release pull request": (pr(head=RELEASE, depth=""), set(jobs) - {"release-pr-rows"}),
    "fork branch named like the release one": (pr(head=RELEASE, repo="fork/r"), NORMAL),
    "stacked pull request": (pr(base="feat/parent"), STACKED),
    "stacked fork pull request": (pr(base="feat/parent", repo="fork/r"), STACKED),
}
for kind, (ctx, want) in kinds.items() if not bad else ():
    skipped, reported = set(), []
    for job, (name, cond, rows) in jobs.items():
        runs = evaluate(cond, ctx)
        if not runs:
            skipped.add(job)
        # A matrix job skipped whole reports its unexpanded name, not its rows.
        reported += (rows if runs else []) if "matrix." in name else [name]
    for job in sorted(skipped ^ want):
        bad.append(f"{kind}: job {job} {'is skipped' if job in skipped else 'runs'}; if that is meant, update `kinds` or STACKED")
    for check in sorted(REQUIRED) if kind != "push" else ():
        times = 0 if want is STACKED and check in VARIANT_ROWS else 1
        if reported.count(check) != times:
            bad.append(f"{kind}: required check '{check}' reports {reported.count(check)} times, not {times}")

if not bad:
    matrix_rows = sorted(r for job, (_, _, rows) in jobs.items() if job != "release-pr-rows" for r in rows)
    if sorted(jobs["release-pr-rows"][2]) != matrix_rows:
        bad.append(f"release-pr-rows does not list the build matrices' rows, {matrix_rows}")

# pgo-check runs nowhere else before a release is tagged: on the release merge
# group, on the row of each architecture that has a committed profile.
try:
    steps = re.split(r"^      - ", keys(bodies["build-and-test"], 4)["steps"][1], flags=re.M)
    (relcand,) = (s for s in steps if "\n        id: relcand\n" in s)
    (pgo,) = (s for s in steps if "make pgo-check" in s)
    if 'echo "release=true" >> "$GITHUB_OUTPUT"' not in relcand:
        bad.append("ci.yml: the relcand step does not write release=true")
    relcand, pgo = (condition(keys("        " + s, 8)) for s in (relcand, pgo))
    for canonical, os in ((True, "ubuntu-24.04"), ("", "ubuntu-24.04-arm")):
        ctx = run("merge_group", **{"matrix.canonical": canonical, "matrix.os": os})
        for release in ("true", "false"):
            ctx["steps.relcand.outputs.release"] = release
            if not evaluate(relcand, ctx) or evaluate(pgo, ctx) != (release == "true"):
                bad.append(f"ci.yml: pgo-check is wrong on {os} for a merge group with release={release}")
except Exception as e:
    bad.append(f"ci.yml: cannot check the pgo-check step: {type(e).__name__}: {e}")

# The pull_request triggers. ci.yml's is bare: every base, and no `edited` (see
# "Stacked PRs" there). The other two leave stacked pull requests out by base.
triggers = {"ci": "merge_group:", "docs": "  branches: [main, devel-aln]\n    paths:"}
triggers["proto-neon-kswv"] = "  branches: [main]\n    paths:"
for flow, after in triggers.items():
    if f"\n  pull_request:\n  {after}\n" not in flows[flow]:
        bad.append(f"{flow}.yml: `pull_request:` is not followed by `{' '.join(after.split())}`")

# Only pull_request runs share a concurrency group or are cancelled.
for flow, text in flows.items():
    m = re.search(r"^concurrency:\n  group: (.*)\n  cancel-in-progress: (.*)\n", text, re.M)
    for ctx in (pr(), run("push"), run("merge_group"), run("workflow_dispatch")) if m else ():
        is_pr = ctx["github.event_name"] == "pull_request"
        got = [evaluate(e, ctx) for e in m.groups()]
        if got != [f"{flow}-pr-7" if is_pr else f"{flow}-run-99", is_pr]:
            bad.append(f"{flow}.yml: on {ctx['github.event_name']}, concurrency group and cancel are {got}")
    if not m:
        bad.append(f"{flow}.yml: cannot read a workflow concurrency group")

for line in bad:
    print(f"FAIL: {line}", file=sys.stderr)
sys.exit(bool(bad))
EOF

if [[ $failures -gt 0 ]]; then
    echo "FAIL: ci_depth_selftest ($failures case(s) failed, listed above; the workflow checks count as one)" >&2
    exit 1
fi
echo "PASS: ci_depth_selftest (8 depth cases: submodule bump, with and without ignore = all; both allocator files; common.mk; a light control; merge_group; a single-parent HEAD. Workflows: job conditions, triggers, release-pr-rows, pgo-check, concurrency groups)"
