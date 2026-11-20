#!/usr/bin/env bash
# scripts/pgo-check-log.sh — the pass/fail step of `make pgo-check`.
#
# Reads the log of a `make PGO_WARN=1` build (pgo-check.log) and lists:
#   - every function with no profile at all ("no profile data available for
#     function"): code added or renamed since training, which a stale-function
#     count cannot see. Listed, never counted against the limit;
#   - every function whose profile clang dropped because its control flow
#     changed since training ("hash mismatch"), COMDAT functions included.
# Fails when the stale functions are more than MAX.
#
# Usage: pgo-check-log.sh LOG MAX [LABEL]
#   LOG    the build log
#   MAX    the most stale functions accepted (PGO_STALE_MAX; 0 at a release)
#   LABEL  names the profile in the summary line (default: LOG)
#
# Exit status: 0 within the limit, 1 over it, 2 on a usage error or a log it
# cannot read.

set -euo pipefail

if (($# < 2 || $# > 3)); then
    echo "usage: ${BASH_SOURCE[0]##*/} LOG MAX [LABEL]" >&2
    exit 2
fi
log=$1
max=$2
label=${3:-$1}
case $max in
    '' | *[!0-9]*)
        echo "pgo-check: the stale-function limit must be a non-negative integer (got '$max')" >&2
        exit 2
        ;;
esac
if [[ ! -r $log ]]; then
    echo "pgo-check: cannot read $log" >&2
    exit 2
fi

# grep exits 1 on no match: that is an empty list, not an error. Read with a
# loop rather than mapfile, which bash 3.2 (macOS's /bin/bash) lacks.
missing=()
while IFS= read -r f; do
    missing+=("$f")
done < <(grep -o 'no profile data available for function [^ ]*' "$log" \
    | sed 's/^no profile data available for function //' | sort -u || true)
stale=()
while IFS= read -r f; do
    stale+=("$f")
done < <(grep -o 'hash mismatch) [^ ]*' "$log" | sed 's/^hash mismatch) //' | sort -u || true)
m=${#missing[@]}
n=${#stale[@]}

if ((m > 0)); then printf '  no profile: %s\n' "${missing[@]}"; fi
echo "pgo-check: $m function(s) with no profile (new or renamed since training; not counted against the limit)"
if ((n > 0)); then printf '  stale: %s\n' "${stale[@]}"; fi
echo "pgo-check: $n function(s) with a stale profile in $label; limit $((10#$max))"
if ((n > 10#$max)); then
    echo "pgo-check: FAIL: refresh the profile (make pgo-generate, then scripts/pgo-train.sh pgo/train.manifest, on x86-64 and arm64; see docs/src/performance/pgo.md#refreshing-the-committed-profiles)" >&2
    exit 1
fi
