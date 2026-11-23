#!/usr/bin/env bash
# test/framework/pipeline_env.sh
#
# Source-only helper for regression scripts whose checks assume mem's default
# pipeline settings. A caller's exported setting would change what a default
# run does (how many BGZF decode workers start, how far the read step runs
# ahead, whether output streams, how batches and cohort slices are cut), so a
# script clears them all at start, and each leg that needs one sets it itself.
# BWA_MEM3_PREREAD_HOLD and BWA3_READS_2BIT are not cleared: no check depends on
# them, output is the same either way, and CI runs input_error_reporting.sh
# with the hold at 0 and at 1. Keeps to bash 3.2 (macOS /bin/bash).
#
#     source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../framework" && pwd)/pipeline_env.sh"
#     clear_pipeline_env

# clear_pipeline_env
#   Unset every pipeline setting listed above in the calling shell.
clear_pipeline_env() {
    unset BWA_MEM3_BGZF_THREADS BWA_MEM3_READ_AHEAD BWA_MEM3_STREAM_OUTPUT BWA_MEM3_STREAM_STATS \
        BWA_MEM3_CHUNK_CAP BWA_MEM3_COHORT_SLICES BWA_MEM3_COHORT_SLICE_ALL \
        BWA_MEM3_COHORT_RAMP_FIRST BWA_MEM3_COHORT_RAMP_RATIO BWA_MEM3_BAM_PERIODIC_SYNC
}
