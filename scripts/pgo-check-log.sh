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
if [[ ! -f $log || ! -r $log ]]; then
    echo "pgo-check: cannot read $log (not a readable file)" >&2
    exit 2
fi

# matches PATTERN: PATTERN's matches in the log, one per line. grep exits 1 on
# no match, an empty list; any other failure is a log it cannot read.
matches() {
    local rc=0
    grep -o "$1" "$log" || rc=$?
    if ((rc > 1)); then
        echo "pgo-check: cannot read $log (grep exit $rc)" >&2
        return 2
    fi
}
missing_hits=$(matches 'no profile data available for function [^ ]*') || exit 2
stale_hits=$(matches 'hash mismatch) [^ ]*') || exit 2
# Read with a loop rather than mapfile, which bash 3.2 (macOS's /bin/bash)
# lacks.
missing=()
while IFS= read -r f; do
    missing+=("$f")
done < <(printf '%s' "${missing_hits:+$missing_hits$'\n'}" \
    | sed 's/^no profile data available for function //' | sort -u)
stale=()
while IFS= read -r f; do
    stale+=("$f")
done < <(printf '%s' "${stale_hits:+$stale_hits$'\n'}" | sed 's/^hash mismatch) //' | sort -u)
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
