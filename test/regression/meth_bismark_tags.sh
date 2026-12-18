#!/usr/bin/env bash
# test/regression/meth_bismark_tags.sh
#
# Regression (#91): bwa-mem3 --meth's Bismark XR/XG/XM tags match the golden
# BAM of EM-seq reads simulated by holodeck 0.3.0. A thin wrapper around
# test/meth/test_bismark_tags.sh, which does the work; this adds what a CI run
# needs on top of it:
#
#   - the pinned holodeck environment is installed first with `pixi install
#     --locked`, so a pixi.lock that is out of date with pixi.toml, or a failed
#     download, is reported as an install failure and not as a test failure;
#   - a SKIP from the child (no pixi on PATH) is a FAIL here. The child skips
#     so that a developer without pixi can run the rest of test/meth/, but a CI
#     step that skips it compares nothing and would still read as green;
#   - the child must print its own PASS: line, so an early `exit 0` that is not
#     the SKIP above cannot pass either.
#
# Inputs:
#   BWA_MEM3       path to the bwa-mem3 binary under test (required)
#   PIXI_MANIFEST  pixi manifest holding holodeck and samtools (optional;
#                  default test/meth/holodeck/pixi.toml)
#   The gitignored test/meth/ref.fa fixture, copied in from a bwa-meth checkout
#   by the "Copy bwa-meth fixtures into test/meth/" step in ci.yml; the child
#   checks for it and says where it comes from.
set -euo pipefail

# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error and no FAIL: line.
if [[ -z ${BWA_MEM3:-} ]]; then
    echo "FAIL: BWA_MEM3 must be set" >&2
    exit 1
fi
if ! command -v pixi > /dev/null 2>&1; then
    echo "FAIL: pixi not on PATH; test/meth/test_bismark_tags.sh would SKIP and compare nothing" >&2
    exit 1
fi

# Both paths are made absolute before the cd below, which would otherwise
# change what a relative path names.
bwa_mem3="$BWA_MEM3"
case "$bwa_mem3" in /*) ;; *) bwa_mem3="$PWD/$bwa_mem3" ;; esac
manifest="${PIXI_MANIFEST:-}"
case "$manifest" in "" | /*) ;; *) manifest="$PWD/$manifest" ;; esac
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
manifest="${manifest:-$PWD/test/meth/holodeck/pixi.toml}"

if ! pixi install --locked --manifest-path "$manifest"; then
    echo "FAIL: pixi install --locked failed for $manifest (is pixi.lock out of date with pixi.toml?)" >&2
    exit 1
fi

log="$(mktemp)"
trap 'rm -f "$log"' EXIT

# pipefail (set above) makes the pipeline's status the child's, not tee's.
status=0
BWA_MEM3="$bwa_mem3" PIXI_MANIFEST="$manifest" bash test/meth/test_bismark_tags.sh 2>&1 \
    | tee "$log" || status=$?
if [[ $status -ne 0 ]]; then
    echo "FAIL: test/meth/test_bismark_tags.sh exited $status"
    exit "$status"
fi
if ! grep -q '^PASS: bismark-tags:' "$log"; then
    echo "FAIL: test/meth/test_bismark_tags.sh exited 0 without its PASS: line (SKIP or early exit; see the log above)"
    exit 1
fi

echo "PASS: --meth Bismark XR/XG/XM tags match holodeck's golden BAM"
