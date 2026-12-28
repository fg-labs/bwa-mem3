#!/usr/bin/env bash
# Exercise the actual standalone runner's result handling without building tests.
# Inputs: optional runner path, used to check an old or mutated implementation.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
runner=${1:-"$HERE/run_unit_tests.sh"}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# Only load definitions; never run builds or touch the host shared-memory registry.
awk '/^\[\[ -x "\$BWAMEM3"/ { exit } { print }' "$runner" > "$work/helpers.sh"
# Older runners defined this helper after the tests instead of in the prefix.
awk '/^run_or_skip\(\)/ { copy = 1 } copy { print } copy && /^}/ { exit }' "$runner" > "$work/optional.sh"
passed=0
failed=0
check() {
    local label=$1 text=$2 status=$3 verdict=$4 want_rc=$5
    local name=${6:-shm_seed_jump_test} helper=${7:-run_with_skips} rc=0
    if bash -c '
        source "$1"
        source "$2"
        child() { printf "%s" "$2"; return "$3"; }
        "$7" "$6" child unused "$3" "$4"
    ' unused "$work/helpers.sh" "$work/optional.sh" "$text" "$status" unused "$name" "$helper" > "$work/out" 2>&1; then
        rc=0
    else
        rc=$?
    fi
    # Compare the whole transcript: echoed child lines cannot impersonate a verdict.
    printf '%s\n%s\n' "$(printf '%s' "$text")" "$verdict" > "$work/want"
    if [[ $rc -ne $want_rc ]] || ! cmp -s "$work/want" "$work/out"; then
        printf 'FAIL: %s reported the wrong transcript or status (got %d, wanted %d)\n' "$label" "$rc" "$want_rc" >&2
        diff -u "$work/want" "$work/out" >&2 || true
        failed=$((failed + 1))
        return
    fi
    passed=$((passed + 1))
}
check empty '' 0 'FAIL: shm_seed_jump_test: empty output' 1
check skip-only $'SKIP: unavailable\n' 0 'FAIL: shm_seed_jump_test: completion summary missing' 1
check missing-summary $'ran some checks\n' 0 'FAIL: shm_seed_jump_test: completion summary missing' 1
check failed-summary $'shm_seed_jump_test: 2 passed, 1 failed, 0 skipped\n' 0 'FAIL: shm_seed_jump_test: failed checks in summary' 1
check empty-summary $'shm_seed_jump_test: 0 passed, 0 failed, 0 skipped\n' 0 'FAIL: shm_seed_jump_test: no checks reported' 1
check wrong-summary $'another_test: 2 passed, 0 failed, 0 skipped\n' 0 'FAIL: shm_seed_jump_test: completion summary missing' 1
check partial $'SKIP: unavailable\nshm_seed_jump_test: 2 passed, 0 failed, 1 skipped\n' 0 $'OK:   shm_seed_jump_test\nSKIP: shm_seed_jump_test: unavailable' 0
check all-skipped $'SKIP: unavailable\nshm_seed_jump_test: 0 passed, 0 failed, 1 skipped\n' 0 $'SKIP: shm_seed_jump_test: no checks executed\nSKIP: shm_seed_jump_test: unavailable' 0
check counted-skip $'shm_seed_jump_test: 0 passed, 0 failed, 1 skipped\n' 0 'SKIP: shm_seed_jump_test: no checks executed' 0
check complete $'shm_seed_jump_test: 2 passed, 0 failed, 0 skipped\n' 0 'OK:   shm_seed_jump_test' 0
check nonzero $'shm_seed_jump_test: 2 passed, 0 failed, 0 skipped\n' 17 'FAIL: shm_seed_jump_test' 1
check trailing-output $'shm_seed_jump_test: 2 passed, 0 failed, 0 skipped\nunfinished\n' 0 'FAIL: shm_seed_jump_test: completion summary missing' 1
check stage $'ok capacity checked\nSKIP: huge pages unavailable\nshm_stage_test: OK\n' 0 $'OK:   shm_stage_test\nSKIP: shm_stage_test: huge pages unavailable' 0 shm_stage_test
check stage-incomplete $'ok capacity checked\n' 0 'FAIL: shm_stage_test: completion summary missing' 1 shm_stage_test
check stage-nonzero $'shm_stage_test: OK\n' 17 'FAIL: shm_stage_test' 1 shm_stage_test
check span $'shm_span_alloc_test: 33 passed, 0 failed\n' 0 'OK:   shm_span_alloc_test' 0 shm_span_alloc_test
check layout $'SKIP: Linux only\nshm_fallback_layout_test: 12 passed, 0 failed, 1 skipped\n' 0 $'OK:   shm_fallback_layout_test\nSKIP: shm_fallback_layout_test: Linux only' 0 shm_fallback_layout_test

# Producer-specific completion markers distinguish partial execution from pure skips.
check unknown-protocol $'OK\n' 0 'FAIL: unregistered_test: unknown completion protocol' 1 unregistered_test run_or_skip
check optional-empty '' 0 'FAIL: shm_round_trip_test: empty output' 1 shm_round_trip_test run_or_skip
check optional-noise $'unfinished\n' 0 'FAIL: shm_round_trip_test: completion summary missing' 1 shm_round_trip_test run_or_skip
check optional-nonzero $'OK\n' 17 'FAIL: shm_round_trip_test' 1 shm_round_trip_test run_or_skip
check optional-skip $'SKIP: foreign registry\n' 0 'SKIP: shm_round_trip_test: foreign registry' 0 shm_round_trip_test run_or_skip
check optional-trailing $'SKIP: unavailable\nunfinished\n' 0 'FAIL: shm_round_trip_test: completion summary missing' 1 shm_round_trip_test run_or_skip
check round-trip $'OK\n' 0 'OK:   shm_round_trip_test' 0 shm_round_trip_test run_or_skip
check meth $'OK\n' 0 'OK:   shm_meth_test' 0 shm_meth_test run_or_skip
check thp $'shm_thp_advise_test: OK (staging and attached segment VmFlags have hg at both ends)\n' 0 'OK:   shm_thp_advise_test' 0 shm_thp_advise_test run_or_skip
check compact $'PASS: shm_compact_occ_test\n' 0 'OK:   shm_compact_occ_test' 0 shm_compact_occ_test run_or_skip
check hugepage-partial $'SKIP: no huge pages\nSKIP: no compatible host\nPASS: shm_compact_occ_hugepage_test\n' 0 $'OK:   shm_compact_occ_hugepage_test\nSKIP: shm_compact_occ_hugepage_test: no huge pages\nSKIP: shm_compact_occ_hugepage_test: no compatible host' 0 shm_compact_occ_hugepage_test run_or_skip
check warning-partial $'SKIP: warning leg unavailable\nPASS: shm_hugepage_warn_test\n' 0 $'OK:   shm_hugepage_warn_test\nSKIP: shm_hugepage_warn_test: warning leg unavailable' 0 shm_hugepage_warn_test run_or_skip
check wrong-marker $'PASS: shm_hugepage_warn_test\n' 0 'FAIL: shm_compact_occ_test: completion summary missing' 1 shm_compact_occ_test run_or_skip
check chr22-skip $'SKIP: reference unset\n' 0 'SKIP: libsais_chr22_diff_test: reference unset' 0 libsais_chr22_diff_test run_or_skip
check chr22 $'OK: libsais_chr22_diff (all 5 artifacts match baseline)\n' 0 'OK:   libsais_chr22_diff_test' 0 libsais_chr22_diff_test run_or_skip
check hg38-skip $'SKIP: slice unset\n' 0 'SKIP: libsais_hg38_slice_diff_test: slice unset' 0 libsais_hg38_slice_diff_test run_or_skip
check hg38 $'OK: libsais_hg38_slice_diff (10 Mbp slice all 5 artifacts match baseline)\n' 0 'OK:   libsais_hg38_slice_diff_test' 0 libsais_hg38_slice_diff_test run_or_skip
check sidecar-skip $'SKIP: no samtools\nPASS: (skipped, no samtools)\n' 0 'SKIP: meth_sidecar_enrich_test: no samtools' 0 meth_sidecar_enrich_test run_or_skip
check sidecar $'PASS: --meth carries original-reference @SQ identity tags (SN+LN matched) and @CO provenance\n' 0 'OK:   meth_sidecar_enrich_test' 0 meth_sidecar_enrich_test run_or_skip
check fake-skip $'PASS: (skipped, no samtools)\n' 0 'FAIL: meth_sidecar_enrich_test: completion summary missing' 1 meth_sidecar_enrich_test run_or_skip
check rg-header $'OK:   [SAM SE] ...\nPASS: meth_rg_header_test\n' 0 'OK:   meth_rg_header_test' 0 meth_rg_header_test run_or_skip
check rg-header-partial $'SKIP: samtools not found; --bam, --meth --bam and the --meth @HD check not run\nPASS: meth_rg_header_test\n' 0 $'OK:   meth_rg_header_test\nSKIP: meth_rg_header_test: samtools not found; --bam, --meth --bam and the --meth @HD check not run' 0 meth_rg_header_test run_or_skip
check rg-header-incomplete $'OK:   [SAM SE] ...\n' 0 'FAIL: meth_rg_header_test: completion summary missing' 1 meth_rg_header_test run_or_skip
if [[ $failed -ne 0 ]]; then
    printf 'FAIL: unit runner self-test (%d passed, %d failed)\n' "$passed" "$failed" >&2
    exit 1
fi
printf 'PASS: unit runner self-test (%d cases)\n' "$passed"
