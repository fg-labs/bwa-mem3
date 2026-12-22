#!/usr/bin/env bash
# Local unit-test harness for the standalone C++ test binaries under test/
# (the $(EXE) list in test/Makefile). Builds, indexes the phiX fixture, runs
# each binary, asserts exit 0 and non-empty output. No hash pinning — that lives in the CI workflow.
#
# Inputs (env):
#   MAKE_ARGS — extra arguments for the top-level make that builds the binaries
#               outside test/Makefile, e.g. "arch=avx2 USE_MIMALLOC=1". They link
#               libbwa.a, so pass the flags it was built with: other flags
#               rewrite .build-flags and rebuild it. Word-split, so no value may
#               contain whitespace.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
BWAMEM3="$ROOT/bwa-mem3"
FIXTURES="$HERE/fixtures"

fail() {
    echo "FAIL: $*" >&2
    exit 1
}
ok() { echo "OK:   $*"; }
skip() { echo "SKIP: $*"; }
# Require the child's final completion summary before reporting executed checks
# as OK. Count-only summaries with no executed checks are skips, not passes.
run_with_skips() {
    local name=$1 out line summary pattern ran
    shift
    out=$("$@" 2>&1) || {
        printf '%s\n' "$out"
        fail "$name"
    }
    printf '%s\n' "$out"
    [[ -n "$out" ]] || fail "$name: empty output"
    summary=${out##*$'\n'}
    if [[ "$name" == shm_stage_test ]]; then
        [[ "$summary" == 'shm_stage_test: OK' ]] || fail "$name: completion summary missing"
        ran=true
    else
        pattern="^$name: (0|[1-9][0-9]*) passed, (0|[1-9][0-9]*) failed(, (0|[1-9][0-9]*) skipped)?$"
        [[ "$summary" =~ $pattern ]] || fail "$name: completion summary missing"
        [[ "${BASH_REMATCH[2]}" == 0 ]] || fail "$name: failed checks in summary"
        if [[ "${BASH_REMATCH[1]}" != 0 ]]; then
            ran=true
        else
            [[ -n "${BASH_REMATCH[4]}" && "${BASH_REMATCH[4]}" != 0 ]] || fail "$name: no checks reported"
            ran=false
        fi
    fi
    if "$ran"; then
        ok "$name"
    else
        skip "$name: no checks executed"
    fi
    while IFS= read -r line; do
        skip "$name: ${line#SKIP: }"
    done < <(grep '^SKIP:' <<< "$out" || true)
}

# Optional integration producers have different completion markers. A final
# prerequisite SKIP means nothing ran; skipped optional legs may precede success.
run_or_skip() {
    local name=$1 out summary expected line
    shift
    out=$("$@" 2>&1) || {
        printf '%s\n' "$out"
        fail "$name"
    }
    printf '%s\n' "$out"
    [[ -n "$out" ]] || fail "$name: empty output"
    summary=${out##*$'\n'}
    case "$name" in
        shm_thp_advise_test) expected='shm_thp_advise_test: OK (staging and attached segment VmFlags have hg at both ends)' ;;
        shm_round_trip_test | shm_meth_test) expected='OK' ;;
        shm_compact_occ_test | shm_compact_occ_hugepage_test | shm_hugepage_warn_test | shm_staged_identity_test) expected="PASS: $name" ;;
        libsais_chr22_diff_test) expected='OK: libsais_chr22_diff (all 5 artifacts match baseline)' ;;
        libsais_hg38_slice_diff_test) expected='OK: libsais_hg38_slice_diff (10 Mbp slice all 5 artifacts match baseline)' ;;
        meth_rg_header_test) expected='PASS: meth_rg_header_test' ;;
        meth_sidecar_enrich_test) expected='PASS: --meth carries original-reference @SQ identity tags (SN+LN matched) and @CO provenance' ;;
        *) fail "$name: unknown completion protocol" ;;
    esac
    if [[ "$summary" == "$expected" ]]; then
        ok "$name"
    elif [[ "$summary" == 'SKIP: '?* ]]; then
        : # The namespaced reasons below are the wrapper verdict for a pure skip.
    elif [[ "$name" == meth_sidecar_enrich_test && "$summary" == 'PASS: (skipped, no samtools)' ]] \
        && grep -q '^SKIP: .' <<< "$out"; then
        : # This producer explicitly marks its all-skipped path with PASS.
    else
        fail "$name: completion summary missing"
    fi
    while IFS= read -r line; do
        skip "$name: ${line#SKIP: }"
    done < <(grep '^SKIP:' <<< "$out" || true)
}

[[ -x "$BWAMEM3" ]] || fail "bwa-mem3 not built at $BWAMEM3 (run 'make' or 'make arm64' first)"

# Build the standalone test binaries, one make job per CPU: about thirty
# compiles and links that depend on nothing but their own sources, libbwa.a and
# the libsais-objs sub-make (an order-only prerequisite, so it runs once, first).
# Built one at a time they were most of this script's time on a CI runner.
# Under -j make's output interleaves, so a failed parallel build is re-run
# serially, which rebuilds only what failed and prints its error last, unmixed.
njobs="$(nproc 2> /dev/null || sysctl -n hw.ncpu 2> /dev/null || echo 1)"
if ! (cd "$HERE" && make -j"$njobs"); then
    echo "test/ make -j$njobs failed; re-running it serially for a readable error" >&2
    (cd "$HERE" && make) || fail "test/ make failed"
    fail "test/ make failed under -j$njobs but not serially (a missing prerequisite in test/Makefile?)"
fi

# Build any test binaries that live outside test/Makefile (MAKE_ARGS: see the header).
read -r -a make_args <<< "${MAKE_ARGS:-}"
(cd "$ROOT" && make -j4 ${make_args[@]+"${make_args[@]}"} shm_section_find_test shm_pack_round_trip_test shm_lock_destroy_test shm_stage_test shm_seed_jump_test shm_span_alloc_test shm_fallback_layout_test shm_thp_advise_test fmi_seed_api_guards_test) > /dev/null \
    || fail "top-level make of the shm/fmi test binaries failed (MAKE_ARGS='${MAKE_ARGS:-}')"

# synthetic_1mb.fa is checked in alongside its committed baselines so the
# byte-diff test stays reproducible across Python versions and platforms.
# A previous version of this script regenerated the FASTA via random.choice;
# random.choice's bytes are deterministic per Python version, but the
# baselines were built from a different generator, so CI ran the diff
# against a mismatched source and flaked.
[[ -s "$FIXTURES/synthetic_1mb.fa" ]] || fail "synthetic_1mb.fa fixture missing at $FIXTURES/synthetic_1mb.fa"

# Build the phiX FMI index if not already present. Check all four artifacts
# that `bwa-mem3 index` produces by default (no `.0123`: mem pac-fetches from
# `.pac`) so a corrupt/partial prior run is re-indexed.
if [[ ! -s "$FIXTURES/phix.fa.bwt.2bit.64" ||
    ! -s "$FIXTURES/phix.fa.amb" ||
    ! -s "$FIXTURES/phix.fa.ann" ||
    ! -s "$FIXTURES/phix.fa.pac" ]]; then
    "$BWAMEM3" index --force "$FIXTURES/phix.fa" > /dev/null 2>&1 || fail "bwa-mem3 index on phix.fa failed"
fi

# Captured output is searched with a herestring, not `echo "$OUT" | grep -q`:
# under pipefail, a writer still writing when grep -q exits at its first match
# dies of SIGPIPE (a race below the pipe buffer, certain beyond it), and the
# pipeline's 141 reads a match as a miss.

# --- fmi_test --------------------------------------------------------------
OUT="$(cd "$HERE" && ./fmi_test "$FIXTURES/phix.fa" "$FIXTURES/reads.fa" 10 19 1 2>&1)"
grep -q 'numReads = 10' <<< "$OUT" || fail "fmi_test: numReads line missing"
grep -q 'totalSmems =' <<< "$OUT" || fail "fmi_test: totalSmems line missing"
grep -qE '\[[0-9]+,[0-9]+\]' <<< "$OUT" || fail "fmi_test: no SMEM output (PRINT_OUTPUT patch not applied?)"
ok "fmi_test"

# --- smem2_test ------------------------------------------------------------
OUT="$(cd "$HERE" && ./smem2_test "$FIXTURES/phix.fa" "$FIXTURES/smem2_input.txt" 5 50 19 1 2>&1)"
grep -q 'numReads = 5' <<< "$OUT" || fail "smem2_test: numReads line missing"
grep -q 'totalSmems =' <<< "$OUT" || fail "smem2_test: totalSmems line missing"
ok "smem2_test"

# --- bwt_seed_strategy_test ------------------------------------------------
# Note: unlike fmi_test and smem2_test, this binary doesn't emit a
# "numReads = N" line. Only assert the post-SW totalSmems marker.
OUT="$(cd "$HERE" && ./bwt_seed_strategy_test "$FIXTURES/phix.fa" "$FIXTURES/bwt_seed_input.fa" 5 50 19 20 2>&1)"
grep -q 'minSeedLen =' <<< "$OUT" || fail "bwt_seed_strategy_test: minSeedLen line missing (read-parsing broken?)"
grep -q 'totalSmems =' <<< "$OUT" || fail "bwt_seed_strategy_test: totalSmems line missing"
ok "bwt_seed_strategy_test"

# --- sa2ref_test -----------------------------------------------------------
OUT_FILE="$(mktemp)"
FKSW="$HERE/fksw.txt"
HEADER_OUT="$(mktemp)"
trap 'rm -f "$OUT_FILE" "$FKSW" "$HEADER_OUT"' EXIT
(cd "$HERE" && ./sa2ref_test "$FIXTURES/phix.fa" "$FIXTURES/sa2ref_input.txt" "$OUT_FILE" 20 > /dev/null 2>&1) || fail "sa2ref_test crashed"
[[ -s "$OUT_FILE" ]] || fail "sa2ref_test: output file empty"
ok "sa2ref_test (wrote $(wc -l < "$OUT_FILE" | tr -d ' ') coords)"

# --- header_insert_test ----------------------------------------------------
(cd "$HERE" && ./header_insert_test 2>&1) | tee "$HEADER_OUT" > /dev/null || fail "header_insert_test crashed"
grep -q 'ALL HEADER INSERT TESTS PASSED' "$HEADER_OUT" \
    || fail "header_insert_test: final banner missing ($(tail -n1 "$HEADER_OUT"))"
ok "header_insert_test"

# --- xeonbsw (main_banded) -------------------------------------------------
(cd "$HERE" && ./xeonbsw -pairs "$FIXTURES/pairs.txt" > /dev/null 2>&1) || fail "xeonbsw crashed"
[[ -s "$FKSW" ]] || fail "xeonbsw: fksw.txt empty (main_banded fksw-write patch not applied?)"
LINES="$(wc -l < "$FKSW" | tr -d ' ')"
[[ "$LINES" -eq 3 ]] || fail "xeonbsw: expected 3 lines in fksw.txt, got $LINES"
ok "xeonbsw ($LINES pair scores emitted)"

# --- bandedswa_zdrop_eweight_test (z-drop gap-extend weighting parity) ------
# Self-contained: generates tandem-repeat fixtures and compares getScores8 to
# the scalar oracle at non-default gap-extend (e_del/e_ins != 1). Exits non-zero
# on any score-field mismatch.
(cd "$HERE" && ./bandedswa_zdrop_eweight_test > /dev/null 2>&1) || fail "bandedswa_zdrop_eweight_test (z-drop e_del/e_ins weighting)"
ok "bandedswa_zdrop_eweight_test (z-drop gap-extend weighting parity)"

# --- pg_cl_escape_test ----------------------------------------------------
# Regression for issue #45 / upstream #293: tabs inside `-R` must not
# bleed into the @PG CL: value. Uses the same phiX fixture as the rest
# of the harness (indexed above if needed).
"$HERE/pg_cl_escape_test.sh" "$BWAMEM3" "$FIXTURES" || fail "pg_cl_escape_test failed"
ok "pg_cl_escape_test"

# Generated prefix/minimal-index fixtures do not depend on the shared phiX index.
BWA_MEM3="$BWAMEM3" "$HERE/regression/meth_index_output.sh" || fail "meth_index_output failed"
ok "meth_index_output"

# --- meth_rg_header_test --------------------------------------------------
# A `-R` read group must be emitted as an @RG header line in --meth mode,
# not just stamped as RG:Z on records (the default path always was). Guards
# the malformed-BAM regression where --meth records referenced an undeclared
# read group ID. Also checks that every record writer (SAM, --bam, --meth),
# and SAM under --compat=bwa-mem2, stamps RG:Z on every record of single-end,
# two-file paired and -p input, and none without -R. Without samtools the
# BAM-container cases are reported as SKIP.
run_or_skip meth_rg_header_test "$HERE/meth_rg_header_test.sh" "$BWAMEM3" "$FIXTURES"

# --- meth_sidecar_enrich_test ---------------------------------------------
# --meth must enrich its consolidated @SQ with the original reference's
# identity tags (M5/UR/AS/SP) from that reference's .hdr/.dict sidecar
# (matched by SN) and forward its @CO/@PG/@RG provenance, while never
# consulting the c2t index's own sidecar.
run_or_skip meth_sidecar_enrich_test "$HERE/meth_sidecar_enrich_test.sh" "$BWAMEM3" "$FIXTURES"

# --- sidecar_id_collision_test --------------------------------------------
# A user @RG/@PG (-R/-H) must replace the index sidecar's record of the same
# type and ID on every writer (SAM, --bam, --meth, --meth --bam), not be
# emitted beside it: SAM requires @RG and @PG IDs to be unique.
"$HERE/sidecar_id_collision_test.sh" "$BWAMEM3" "$FIXTURES" || fail "sidecar_id_collision_test failed"
ok "sidecar_id_collision_test"

# --- index_alt_sidecar_warn_test ------------------------------------------
# `index` must warn when the reference has ALT contigs (<prefix>.alt) but the
# header sidecar supplies @SQ with no AH tag -- the Picard/GATK .dict case,
# where ALT status is silently lost from every output header. It must stay quiet
# with no sidecar, with no ALT contig, and when the sidecar already carries
# AH:*. The remaining --compat and --bam gating is covered at `mem` level by
# regression/header_parity.sh.
"$HERE/index_alt_sidecar_warn_test.sh" "$BWAMEM3" || fail "index_alt_sidecar_warn_test failed"
ok "index_alt_sidecar_warn_test"

# --- resa_byte_identity_test ----------------------------------------------
# `re-sa` must resample an index's on-disk SA table to a file byte-identical to
# `index -u` at the same rate (densify and coarsen), deterministically across
# thread counts, no-op on the current rate, and leave alignments unchanged.
"$HERE/resa_byte_identity_test.sh" "$BWAMEM3" "$FIXTURES" || fail "resa_byte_identity_test failed"
ok "resa_byte_identity_test"

# --- help_prescan_test ----------------------------------------------------
# `mem --help` pre-scan must not match `--help` when it is the value of
# an option that takes an argument (-R, -o, --set-as-failed, ...).
"$HERE/help_prescan_test.sh" "$BWAMEM3" "$FIXTURES" || fail "help_prescan_test failed"
ok "help_prescan_test"

# --- proc_freq_calibration_test -------------------------------------------
# Startup must not sleep to calibrate proc_freq (it used to sleep(1) on
# every invocation, which dominated this very suite), and the replacement
# (proc_freq_resolve in src/profiling.cpp: CNTFRQ_EL0 on aarch64, measured
# over the run elsewhere) must still report a plausible tick rate and index
# time. test/unit/test_proc_freq.cpp covers its branches.
"$HERE/proc_freq_calibration_test.sh" "$BWAMEM3" "$FIXTURES" || fail "proc_freq_calibration_test failed"
ok "proc_freq_calibration_test"

# --- bam_compress_warn_test -----------------------------------------------
# The compressed-BAM (--bam=N, N>0) single-writer-thread warning must fire
# once, from the resolved --bam level, not once per occurrence and not for a
# level a later --bam=0 overrides.
"$HERE/bam_compress_warn_test.sh" "$BWAMEM3" "$FIXTURES" || fail "bam_compress_warn_test failed"
ok "bam_compress_warn_test"

# --- fast_preset_test -----------------------------------------------------
# --fast bundles the four characterized speed levers; explicit flags override;
# default path stays clean. Asserts on the resolved-opts audit line.
"$HERE/fast_preset_test.sh" "$BWAMEM3" "$FIXTURES" || fail "fast_preset_test failed"
ok "fast_preset_test"

# --- min_ext_len_safety_test ----------------------------------------------
# The --min-ext-len short-seed filter must never empty a chain: an all-short
# chain is left intact, so a huge --min-ext-len is a no-op (== default), not a
# read-dropping cliff. Regression for the smoke-1M low-mappability collapse.
"$HERE/min_ext_len_safety_test.sh" "$BWAMEM3" "$FIXTURES" || fail "min_ext_len_safety_test failed"
ok "min_ext_len_safety_test"

# --- tight_band_xs_test ---------------------------------------------------
# The exact retry ladder must not stop early on a tight_band proof: the early
# stop recorded a narrower a->w than the full ladder, which changed the
# contained-seed purge and so XS on a 306 bp read.
"$HERE/tight_band_xs_test.sh" "$BWAMEM3" "$FIXTURES" || fail "tight_band_xs_test failed"
ok "tight_band_xs_test"

# --- ladder_rungs_test ----------------------------------------------------
# The exact retry ladder has upstream's two rungs (w, 2w); --adaptive-band's
# narrowing tiers keep four. Checks bwa 0.7.19's record for a 900 bp
# staircase read (right and left extension) and a read shaped for the
# adaptive rungs.
"$HERE/ladder_rungs_test.sh" "$BWAMEM3" "$FIXTURES" || fail "ladder_rungs_test failed"
ok "ladder_rungs_test"

# --- ungapped_hit_parity_test ---------------------------------------------
# The ungapped fast path's HIT commit must reproduce the extension kernel:
# strict record tie-break (-L 0, -O 20) and the z-drop guard (-d 3).
"$HERE/ungapped_hit_parity_test.sh" "$BWAMEM3" "$FIXTURES" || fail "ungapped_hit_parity_test failed"
ok "ungapped_hit_parity_test"

# --- smem_lockstep_parity_test --------------------------------------------
OUT="$(cd "$HERE" && ./smem_lockstep_parity_test "$FIXTURES/phix.fa" 2>&1)"
CASES_PASSED="$(echo "$OUT" | sed -nE 's/^([0-9]+) \/ ([0-9]+) cases passed$/\1/p')"
CASES_TOTAL="$(echo "$OUT" | sed -nE 's/^([0-9]+) \/ ([0-9]+) cases passed$/\2/p')"
[[ -n "$CASES_TOTAL" ]] || fail "smem_lockstep_parity_test: no summary line"
[[ "$CASES_PASSED" == "$CASES_TOTAL" ]] || fail "smem_lockstep_parity_test: $CASES_PASSED / $CASES_TOTAL cases passed"
ok "smem_lockstep_parity_test ($CASES_PASSED / $CASES_TOTAL)"

# --- bwtseed_lockstep_parity_test -----------------------------------------
OUT="$(cd "$HERE" && ./bwtseed_lockstep_parity_test "$FIXTURES/phix.fa" 2>&1)"
CASES_PASSED="$(echo "$OUT" | sed -nE 's/^([0-9]+) \/ ([0-9]+) cases passed$/\1/p')"
CASES_TOTAL="$(echo "$OUT" | sed -nE 's/^([0-9]+) \/ ([0-9]+) cases passed$/\2/p')"
[[ -n "$CASES_TOTAL" ]] || fail "bwtseed_lockstep_parity_test: no summary line"
[[ "$CASES_PASSED" == "$CASES_TOTAL" ]] || fail "bwtseed_lockstep_parity_test: $CASES_PASSED / $CASES_TOTAL cases passed"
ok "bwtseed_lockstep_parity_test ($CASES_PASSED / $CASES_TOTAL)"

# --- seed_jump_table_test --------------------------------------------------
# Every seed jump table entry vs the stepped walk, at depths 2-5 and 12 and
# several builder thread counts, and at depths 2-4 against a brute-force count
# and suffix array of the index text; that both lockstep drivers read the table;
# BWA3_BWTSEED_JUMP parsing; the build_seed_jump=false opt-out (load_index,
# fmi_seed_open); and the shm attach path. Stages phiX in shm when the host
# allows it and no index is already staged there (it skips rather than drop one).
if OUT="$(cd "$HERE" && env -u BWA3_BWTSEED_JUMP ./seed_jump_table_test "$FIXTURES/phix.fa" 2>&1)"; then
    CASES_PASSED="$(echo "$OUT" | sed -nE 's/^([0-9]+) \/ ([0-9]+) cases passed$/\1/p')"
    CASES_TOTAL="$(echo "$OUT" | sed -nE 's/^([0-9]+) \/ ([0-9]+) cases passed$/\2/p')"
    [[ -n "$CASES_TOTAL" && "$CASES_PASSED" == "$CASES_TOTAL" ]] \
        || {
            echo "$OUT"
            fail "seed_jump_table_test: ${CASES_PASSED:-?} / ${CASES_TOTAL:-?} cases passed"
        }
    ok "seed_jump_table_test ($CASES_PASSED / $CASES_TOTAL)"
else
    echo "$OUT"
    fail "seed_jump_table_test: non-zero exit"
fi

# --- the two lockstep parity tests under BWA3_BWTSEED_JUMP ----------------
# The jump-table depth is a speed knob only: every accepted depth (0 = no
# table, and each of 2..12; 3 is the deepest level the table builder fills
# serially, 12 builds a 358 MB table) must pass every case, each of which
# compares the lockstep driver (which reads the table) with the scalar driver
# (which never does), with the same per-case lines (seed and SMEM counts) as
# the default depth. Each run takes well under a second on the fixture. A malformed
# or out-of-range value must be reported, with the default depth used, so its
# output also equals the default's.
jump_case_lines() { grep -E '^\[(PASS|FAIL|SKIP)\]|cases passed$' || true; }
for t in smem_lockstep_parity_test bwtseed_lockstep_parity_test; do
    DEF_OUT="$(cd "$HERE" && env -u BWA3_BWTSEED_JUMP ./"$t" "$FIXTURES/phix.fa" 2>&1)" \
        || {
            echo "$DEF_OUT"
            fail "$t (default depth): non-zero exit"
        }
    DEF="$(printf '%s\n' "$DEF_OUT" | jump_case_lines)"
    # A default run that printed no case lines would make every comparison
    # below pass vacuously.
    grep -qE '^[0-9]+ / [0-9]+ cases passed$' <<< "$DEF" \
        || {
            echo "$DEF_OUT"
            fail "$t (default depth): no case summary to compare the other depths with"
        }
    for depth in 0 2 3 4 5 6 7 8 9 10 11 12; do
        OUT="$(cd "$HERE" && BWA3_BWTSEED_JUMP=$depth ./"$t" "$FIXTURES/phix.fa" 2>&1)" \
            || {
                echo "$OUT"
                fail "$t (BWA3_BWTSEED_JUMP=$depth): non-zero exit"
            }
        [[ "$(printf '%s\n' "$OUT" | jump_case_lines)" == "$DEF" ]] \
            || {
                echo "$OUT"
                fail "$t (BWA3_BWTSEED_JUMP=$depth): case lines differ from the default depth"
            }
        ok "$t (BWA3_BWTSEED_JUMP=$depth)"
    done
    for bad in 1 13 abc; do
        OUT="$(cd "$HERE" && BWA3_BWTSEED_JUMP=$bad ./"$t" "$FIXTURES/phix.fa" 2>&1)" \
            || {
                echo "$OUT"
                fail "$t (BWA3_BWTSEED_JUMP=$bad): non-zero exit"
            }
        grep -qF "BWA3_BWTSEED_JUMP=\"$bad\" is not 0 or an integer in [2, 12]; ignoring it and using the default depth " <<< "$OUT" \
            || {
                echo "$OUT"
                fail "$t (BWA3_BWTSEED_JUMP=$bad): no invalid-value message"
            }
        [[ "$(printf '%s\n' "$OUT" | jump_case_lines)" == "$DEF" ]] \
            || {
                echo "$OUT"
                fail "$t (BWA3_BWTSEED_JUMP=$bad): case lines differ from the default depth"
            }
        ok "$t (BWA3_BWTSEED_JUMP=$bad reported, default used)"
    done
done

# --- backwardext_konly_parity_test ----------------------------------------
# Direct kernel parity: backwardExt_konly vs the full backwardExt across a sweep
# of block offsets, locking the s==1 MSB-first bit path (bit CP_MASK-pos), which
# had a real byte-identity bug during development.
if OUT="$(cd "$HERE" && ./backwardext_konly_parity_test "$FIXTURES/phix.fa" 2>&1)"; then
    grep -q "backwardExt_konly PARITY PASS" <<< "$OUT" \
        || fail "backwardext_konly_parity_test: no PASS line"
    ok "backwardext_konly_parity_test"
else
    echo "$OUT"
    fail "backwardext_konly_parity_test: non-zero exit"
fi

# --- sa_lookup_sentinel_parity_test ---------------------------------------
# Prefetch SA-lookup pipeline (get_sa_entries_prefetch/call_one_step) vs the
# scalar get_sa_entry_compressed over EVERY suffix-array row. The sentinel ($)
# row is where call_one_step dropped the accumulated LF offset (reported hits in
# the first few bases of the concatenated reference too far left); this sweep
# catches that row and is byte-identical elsewhere.
if OUT="$(cd "$HERE" && ./sa_lookup_sentinel_parity_test "$FIXTURES/phix.fa" 2>&1)"; then
    grep -q "^PASS:" <<< "$OUT" \
        || fail "sa_lookup_sentinel_parity_test: no PASS line"
    ok "sa_lookup_sentinel_parity_test"
else
    echo "$OUT"
    fail "sa_lookup_sentinel_parity_test: non-zero exit"
fi

# --- backwardext_parity_test ----------------------------------------------
# Full backwardExt (k, l, s) vs a scalar reference computed straight from the
# checkpoint blocks, across block offsets, interval sizes and all four bases;
# gates the arm64 vector occurrence path lane by lane, including the suffix
# sum that feeds l.
if OUT="$(cd "$HERE" && ./backwardext_parity_test "$FIXTURES/phix.fa" 2>&1)"; then
    grep -q "backwardExt PARITY PASS" <<< "$OUT" \
        || fail "backwardext_parity_test: no PASS line"
    ok "backwardext_parity_test"
else
    echo "$OUT"
    fail "backwardext_parity_test: non-zero exit"
fi

# --- sa_resolve_parity_test ------------------------------------------------
# The pipelined compressed-SA resolver (get_sa_entries_prefetch, whose lanes
# take call_one_step's LF step, sa_lf_step_one) vs a scalar LF walk computed
# straight from the checkpoint blocks, over every SA row of the fixture plus
# strided multi-occurrence intervals; gates the branchless symbol select (NEON
# and x86 arms) and the NEON occurrence popcount in that step.
if OUT="$(cd "$HERE" && env -u BWA3_SA_LANES ./sa_resolve_parity_test "$FIXTURES/phix.fa" 2>&1)"; then
    if grep -q "SA resolve PARITY PASS" <<< "$OUT"; then
        ok "sa_resolve_parity_test"
    else
        echo "$OUT"
        fail "sa_resolve_parity_test: no PASS line"
    fi
else
    echo "$OUT"
    fail "sa_resolve_parity_test: non-zero exit"
fi

# Same parity gate, but with the resolver's lane count forced to 1 (the
# non-default extreme of BWA3_SA_LANES). The lane count is a prefetch-depth
# knob only -- coordinates are stored by position -- so a PASS here against the
# same scalar oracle pins that "the lane count does not affect results".
if OUT="$(cd "$HERE" && BWA3_SA_LANES=1 ./sa_resolve_parity_test "$FIXTURES/phix.fa" 2>&1)"; then
    if grep -q "SA resolve PARITY PASS" <<< "$OUT"; then
        ok "sa_resolve_parity_test (BWA3_SA_LANES=1)"
    else
        echo "$OUT"
        fail "sa_resolve_parity_test (BWA3_SA_LANES=1): no PASS line"
    fi
else
    echo "$OUT"
    fail "sa_resolve_parity_test (BWA3_SA_LANES=1): non-zero exit"
fi

# Same parity gate, but with the resolver's lane count forced to 64 (the
# non-default extreme of BWA3_SA_LANES). The lane count is a prefetch-depth
# knob only -- coordinates are stored by position -- so a PASS here against the
# same scalar oracle pins that "the lane count does not affect results".
if OUT="$(cd "$HERE" && BWA3_SA_LANES=64 ./sa_resolve_parity_test "$FIXTURES/phix.fa" 2>&1)"; then
    if grep -q "SA resolve PARITY PASS" <<< "$OUT"; then
        ok "sa_resolve_parity_test (BWA3_SA_LANES=64)"
    else
        echo "$OUT"
        fail "sa_resolve_parity_test (BWA3_SA_LANES=64): no PASS line"
    fi
else
    echo "$OUT"
    fail "sa_resolve_parity_test (BWA3_SA_LANES=64): non-zero exit"
fi

# And at the two compiled-in defaults, 48 (arm64) and 40 (x86_64), so each
# host's parity run exercises the other architecture's default too: the
# no-env run above pins only whichever default this build compiled in.
for lanes in 48 40; do
    if OUT="$(cd "$HERE" && BWA3_SA_LANES=$lanes ./sa_resolve_parity_test "$FIXTURES/phix.fa" 2>&1)"; then
        if grep -q "SA resolve PARITY PASS" <<< "$OUT"; then
            ok "sa_resolve_parity_test (BWA3_SA_LANES=$lanes)"
        else
            echo "$OUT"
            fail "sa_resolve_parity_test (BWA3_SA_LANES=$lanes): no PASS line"
        fi
    else
        echo "$OUT"
        fail "sa_resolve_parity_test (BWA3_SA_LANES=$lanes): non-zero exit"
    fi
done

# --- the seeding and SA parity tests under the compact checkpoint layout ---
# BWA3_COMPACT_OCC=1 (mem --compact-occ) holds the occurrence checkpoints in the
# 32-byte compact layout, read by a separate instantiation of every seeding and
# SA-resolution driver. Each test below compares a driver or kernel with a
# reference computed from the index file's own records or with the scalar
# driver, so it must pass under the compact layout too, and the lockstep tests'
# per-case lines (seed and SMEM counts) must equal the default layout's. Each
# binary prints the layout it loaded, and each run must report the one it asked
# for: a renamed variable, or a constructor that stopped reading it, would
# otherwise run every compact leg on the default layout and pass.
compact_case_lines() { grep -E '^\[(PASS|FAIL|SKIP)\]|cases passed$' || true; }
# layout_is <output> <default|compact|paired>: the binary loaded that layout
layout_is() { grep -qx "occurrence checkpoint layout: $2" <<< "$1"; }
for t in smem_lockstep_parity_test bwtseed_lockstep_parity_test seed_jump_table_test; do
    DEF_OUT="$(cd "$HERE" && env -u BWA3_COMPACT_OCC -u BWA3_BWTSEED_JUMP -u BWA3_TEST_PAIRED_COUNTS ./"$t" "$FIXTURES/phix.fa" 2>&1)" \
        || {
            echo "$DEF_OUT"
            fail "$t (default layout): non-zero exit"
        }
    layout_is "$DEF_OUT" default || {
        echo "$DEF_OUT"
        fail "$t (default layout): did not report the default checkpoint layout"
    }
    DEF="$(printf '%s\n' "$DEF_OUT" | compact_case_lines)"
    grep -qE '^[0-9]+ / [0-9]+ cases passed$' <<< "$DEF" \
        || {
            echo "$DEF_OUT"
            fail "$t (default layout): no case summary to compare the compact layout with"
        }
    OUT="$(cd "$HERE" && env -u BWA3_BWTSEED_JUMP -u BWA3_TEST_PAIRED_COUNTS BWA3_COMPACT_OCC=1 ./"$t" "$FIXTURES/phix.fa" 2>&1)" \
        || {
            echo "$OUT"
            fail "$t (BWA3_COMPACT_OCC=1): non-zero exit"
        }
    layout_is "$OUT" compact || {
        echo "$OUT"
        fail "$t (BWA3_COMPACT_OCC=1): did not load the compact checkpoint layout"
    }
    [[ "$(printf '%s\n' "$OUT" | compact_case_lines)" == "$DEF" ]] \
        || {
            echo "$OUT"
            fail "$t (BWA3_COMPACT_OCC=1): case lines differ from the default layout"
        }
    ok "$t (BWA3_COMPACT_OCC=1)"
    # The paired form of the compact layout (--low-memory's counts over the row
    # samples): the two lockstep harnesses select it with BWA3_TEST_PAIRED_COUNTS=1,
    # and its lockstep drivers are separate instantiations.
    [[ $t == seed_jump_table_test ]] && continue
    OUT="$(cd "$HERE" && env -u BWA3_BWTSEED_JUMP -u BWA3_COMPACT_OCC BWA3_TEST_PAIRED_COUNTS=1 ./"$t" "$FIXTURES/phix.fa" 2>&1)" \
        || {
            echo "$OUT"
            fail "$t (BWA3_TEST_PAIRED_COUNTS=1): non-zero exit"
        }
    layout_is "$OUT" paired || {
        echo "$OUT"
        fail "$t (BWA3_TEST_PAIRED_COUNTS=1): did not load the paired checkpoint layout"
    }
    [[ "$(printf '%s\n' "$OUT" | compact_case_lines)" == "$DEF" ]] \
        || {
            echo "$OUT"
            fail "$t (BWA3_TEST_PAIRED_COUNTS=1): case lines differ from the default layout"
        }
    ok "$t (BWA3_TEST_PAIRED_COUNTS=1)"
done
for spec in "backwardext_konly_parity_test:backwardExt_konly PARITY PASS" \
    "backwardext_parity_test:backwardExt PARITY PASS" \
    "sa_lookup_sentinel_parity_test:PASS:" \
    "sa_resolve_parity_test:SA resolve PARITY PASS"; do
    t="${spec%%:*}"
    marker="${spec#*:}"
    if OUT="$(cd "$HERE" && env -u BWA3_SA_LANES BWA3_COMPACT_OCC=1 ./"$t" "$FIXTURES/phix.fa" 2>&1)"; then
        grep -qF "$marker" <<< "$OUT" \
            || {
                echo "$OUT"
                fail "$t (BWA3_COMPACT_OCC=1): no PASS line"
            }
        layout_is "$OUT" compact || {
            echo "$OUT"
            fail "$t (BWA3_COMPACT_OCC=1): did not load the compact checkpoint layout"
        }
        ok "$t (BWA3_COMPACT_OCC=1)"
    else
        echo "$OUT"
        fail "$t (BWA3_COMPACT_OCC=1): non-zero exit"
    fi
done

# --- long-read end-to-end (issue 44) --------------------------------------
# Pre-fix, reads > 151 bp overran the per-thread SMEM buffer (segfault) and
# reads > 512 bp tripped the MAX_READ_LEN_FOR_LOCKSTEP assert. Post-fix the
# SMEM and lockstep-slot buffers are sized per-batch, so these must align
# cleanly and produce SAM lines.
for LEN_FQ in long_read_300bp long_read_1kbp long_read_3kbp; do
    RAW="$("$BWAMEM3" mem "$FIXTURES/phix.fa" "$FIXTURES/${LEN_FQ}.fq" 2> /dev/null)" \
        || fail "bwa-mem3 mem ${LEN_FQ}.fq: non-zero exit (crash regression)"
    OUT="$(printf '%s\n' "$RAW" | grep -v '^@' || true)"
    [[ -n "$OUT" ]] || fail "bwa-mem3 mem ${LEN_FQ}.fq: no SAM records emitted"
    # Every record should be a successful alignment (not flag 4 = unmapped).
    UNMAPPED="$(echo "$OUT" | awk '$2 == 4 || $2 == 2052' | wc -l | tr -d ' ')"
    [[ "$UNMAPPED" == "0" ]] || fail "bwa-mem3 mem ${LEN_FQ}.fq: $UNMAPPED unmapped record(s)"
    # Exactly one primary record (neither 0x100 nor 0x800) per input read, by
    # name: a total alone would pass one read reported twice and another lost.
    WANT="$(awk 'NR % 4 == 1 { sub(/^@/, "", $1); print $1 }' "$FIXTURES/${LEN_FQ}.fq" | sort)"
    PRIMARY="$(echo "$OUT" | awk '{ f = int($2) } int(f / 256) % 2 == 0 && int(f / 2048) % 2 == 0 { print $1 }' | sort)"
    [[ "$PRIMARY" == "$WANT" ]] \
        || fail "bwa-mem3 mem ${LEN_FQ}.fq: primary records are not one per input read; got: ${PRIMARY//$'\n'/ }"
    ok "bwa-mem3 mem ${LEN_FQ}.fq (all records mapped)"
done

# --- ultra-long-read crash regression (read length > INT16_MAX) -----------
# Pre-fix, read positions in the SMEM seeding path were int16_t:
# query_pos_array (FMI_search getSMEMsAllPos/OnePos/lockstep + caller's
# mmc->query_pos_ar), BatchSlot.start_pos/next_x, and the walk index `x`
# in bwtSeedStrategyAllPosOneThread. For a read longer than INT16_MAX
# (32767) bp the position incremented past 32767 and wrapped negative, so
# the re-seed loops (`while (x < readlength)` and the getSMEMsAllPos
# do/while) never advanced past the wrap point. They emitted SMEMs without
# bound until matchArray overran -> heap corruption / SIGSEGV. The
# 300bp-3kbp cases above all stay under 32767 and never exposed it; phiX
# (~5 kb) is too small to host the alignment, so use the checked-in 1 Mb
# synthetic reference and a 40 kb read sliced from it.
SYN="$FIXTURES/synthetic_1mb.fa"
if [[ ! -s "$SYN.bwt.2bit.64" || ! -s "$SYN.amb" ||
    ! -s "$SYN.ann" || ! -s "$SYN.pac" ]]; then
    "$BWAMEM3" index --force "$SYN" > /dev/null 2>&1 || fail "bwa-mem3 index on synthetic_1mb.fa failed"
fi
# Slice a 40 kb read (> 32767) from the middle of the reference so it maps
# back cleanly. Derived at run time rather than committed as a fixture.
ULTRALONG_FA="$(mktemp "$HERE/.ultralong_40kbp.XXXXXX.fa")"
# Append to (don't replace) the EXIT trap installed earlier so the temp FASTA
# is removed on early failure or in parallel runs, not just on success.
trap 'rm -f "$OUT_FILE" "$FKSW" "$HEADER_OUT" "$ULTRALONG_FA"' EXIT
awk 'NR==1 && /^>/ {next} {seq = seq $0}
     END { print ">ultralong_40kbp"; print substr(seq, 100001, 40000) }' \
    "$SYN" > "$ULTRALONG_FA"
LR_LEN="$(awk 'NR==2 {print length($0)}' "$ULTRALONG_FA")"
[[ "$LR_LEN" -gt 32767 ]] || fail "ultralong fixture is ${LR_LEN}bp, need > 32767 (INT16_MAX)"
RAW="$("$BWAMEM3" mem "$SYN" "$ULTRALONG_FA" 2> /dev/null)" \
    || fail "bwa-mem3 mem ultralong ${LR_LEN}bp: non-zero exit (int16 position-overflow regression)"
OUT="$(printf '%s\n' "$RAW" | grep -v '^@' || true)"
[[ -n "$OUT" ]] || fail "bwa-mem3 mem ultralong: no SAM records emitted"
# The primary record (flag < 256, not 4=unmapped) must align.
PRIMARY_MAPPED="$(echo "$OUT" | awk '$2 < 256 && $2 != 4 {c++} END {print c+0}')"
[[ "$PRIMARY_MAPPED" -ge 1 ]] || fail "bwa-mem3 mem ultralong ${LR_LEN}bp: primary read unmapped"
rm -f "$ULTRALONG_FA" # cleaned here on success; EXIT trap covers early-failure paths
ok "bwa-mem3 mem ultralong ${LR_LEN}bp (> 32767, mapped)"

# --- interleaved -p mode regression --------------------------------------
# Bugs covered:
#  - Empty/zero-length-read batches (which a malformed FASTQ that bseq parses
#    as a single 0-bp record would trigger) used to fall through the lazy-init
#    grow checks with NULL per-thread buffers and SEGV in the populate loop.
#    mem_kernel1_core now returns before seeding a zero-base block.
#  - The OLD `tot_len >= mmc->wsize_mem[tid]` grow block in mem_kernel1_core
#    used to fire when both sides were 0, calling _mm_realloc(NULL, 0, 0, ...)
#    which returns NULL and then exit(1) on the post-collect check. The
#    seeding buffers are now sized per block by mem_seed_scratch_reserve
#    (called only for a block with bases), each with its own capacity, and
#    mem_collect_smem grows matchArray further for rounds 2 and 3.
PE_TMP="$(mktemp -d)"
# Append to (don't replace) the EXIT trap installed earlier for OUT_FILE /
# FKSW / HEADER_OUT — overwriting it would leak those paths once this block
# runs.
trap 'rm -f "$OUT_FILE" "$FKSW" "$HEADER_OUT"; rm -rf "$PE_TMP"' EXIT

# Build a small properly-interleaved FASTQ from phix. Use python so the
# fixture is generated programmatically (per repo convention) and so the
# interleaving is correct at FASTQ-record granularity.
python3 - "$FIXTURES/phix.fa" "$PE_TMP/interleaved.fq" << 'PY'
import random, sys
ref_path, out_path = sys.argv[1], sys.argv[2]
ref = ''
with open(ref_path) as f:
    next(f)
    for line in f:
        ref += line.strip()
random.seed(42)
N, RL, INS = 50, 120, 280
comp = str.maketrans('ACGTN', 'TGCAN')
with open(out_path, 'w') as out:
    for i in range(N):
        pos = random.randint(0, len(ref) - INS)
        r1 = ref[pos:pos+RL]
        r2 = ref[pos+INS-RL:pos+INS][::-1].translate(comp)
        q  = 'I' * RL
        out.write(f'@pe{i}/1\n{r1}\n+\n{q}\n')
        out.write(f'@pe{i}/2\n{r2}\n+\n{q}\n')
PY

OUT="$("$BWAMEM3" mem -p "$FIXTURES/phix.fa" "$PE_TMP/interleaved.fq" 2> /dev/null)" \
    || fail "bwa-mem3 mem -p interleaved.fq: non-zero exit (crash regression)"
RECORDS="$(printf '%s\n' "$OUT" | grep -cv '^@' || true)"
[[ "$RECORDS" -ge 100 ]] || fail "bwa-mem3 mem -p: expected >=100 records (50 pairs × 2), got $RECORDS"
ok "bwa-mem3 mem -p interleaved.fq ($RECORDS records)"

# Empty FASTQ + zero-length-read FASTQ regressions for the empty-batch
# defensive path in mem_collect_smem / mem_kernel1_core.
: > "$PE_TMP/empty.fq"
"$BWAMEM3" mem "$FIXTURES/phix.fa" "$PE_TMP/empty.fq" > /dev/null 2>&1 \
    || fail "bwa-mem3 mem on empty FASTQ: non-zero exit"
ok "bwa-mem3 mem on empty FASTQ (no crash)"

printf '@zero\n\n+\n\n' > "$PE_TMP/zero.fq"
"$BWAMEM3" mem "$FIXTURES/phix.fa" "$PE_TMP/zero.fq" > /dev/null 2>&1 \
    || fail "bwa-mem3 mem on zero-length read: non-zero exit"
ok "bwa-mem3 mem on zero-length read (no crash)"

# --- packed_text_test ------------------------------------------------------
(cd "$HERE" && ./packed_text_test) || fail "packed_text_test"
ok "packed_text_test"

# --- system_test -----------------------------------------------------------
(cd "$HERE" && ./system_test) || fail "system_test"
ok "system_test"

# --- libsais byte-diff against committed baselines -------------------------
(cd "$HERE" && ./libsais_index_diff_test.sh) || fail "libsais_index_diff_test"
ok "libsais_index_diff_test"

# --- libsais determinism across thread counts ------------------------------
(cd "$HERE" && ./libsais_determinism_test.sh) || fail "libsais_determinism_test"
ok "libsais_determinism_test"

# --- libsais chr22 byte-diff (skips if scratch fixture absent) -------------
run_or_skip libsais_chr22_diff_test "$HERE/libsais_chr22_diff_test.sh"

# --- libsais 10 Mbp hg38 slice byte-diff (skips if scratch fixture absent) -
run_or_skip libsais_hg38_slice_diff_test "$HERE/libsais_hg38_slice_diff_test.sh"

# --- libsais --max-memory peak-RSS budget test -----------------------------
(cd "$HERE" && ./libsais_memory_budget_test.sh) || fail "libsais_memory_budget_test"
ok "libsais_memory_budget_test"

# --- index_budget_preflight (regression script) -----------------------------
# A plain `index` rejected for its memory budget must leave an existing index
# at the prefix byte-identical: the budget is checked before any output file is
# replaced, so a rejected rebuild cannot mix two references' index files. Run
# here too so the Linux ARM64 row covers it, not only canonical-regressions.
BWA_MEM3="$BWAMEM3" "$HERE/regression/index_budget_preflight.sh" || fail "index_budget_preflight failed"
ok "index_budget_preflight"

# Ordinary indexing requires explicit consent before replacing existing outputs.
BWA_MEM3="$BWAMEM3" "$HERE/regression/index_overwrite.sh" || fail "index_overwrite failed"
ok "index_overwrite"

# --- shm_section_find_test (unit: section-find helper) -----------------------
echo "==> shm_section_find_test"
(cd "$ROOT" && ./shm_section_find_test)
echo "OK:   shm_section_find_test"

# --- shm_lock_destroy_test (unit: bwa_shm_destroy unlinks /bwactl_lock) ------
echo "==> shm_lock_destroy_test"
(cd "$ROOT" && ./shm_lock_destroy_test)
echo "OK:   shm_lock_destroy_test"

# --- shm_stage_test (unit: short stager lock, interrupted/failed stage) ------
echo "==> shm_stage_test"
stage_test() { (cd "$ROOT" && env -u BWA3_BWTSEED_JUMP ./shm_stage_test "$FIXTURES/phix.fa"); }
run_with_skips shm_stage_test stage_test

# --- shm_seed_jump_test (unit: the staged seed jump table, private names) ----
echo "==> shm_seed_jump_test"
seed_jump_test() { (cd "$ROOT" && env -u BWA3_BWTSEED_JUMP ./shm_seed_jump_test "$FIXTURES/phix.fa"); }
run_with_skips shm_seed_jump_test seed_jump_test

# --- shm_span_alloc_test (wide compact staging allocation rollback) --------
echo "==> shm_span_alloc_test"
span_alloc_test() { (cd "$ROOT" && env -u BWA3_BWTSEED_JUMP ./shm_span_alloc_test "$FIXTURES/phix.fa"); }
run_with_skips shm_span_alloc_test span_alloc_test

# --- shm_fallback_layout_test (generated index, exact 4 KiB fallback) -------
echo "==> shm_fallback_layout_test"
fallback_layout_test() { (cd "$ROOT" && ./shm_fallback_layout_test); }
run_with_skips shm_fallback_layout_test fallback_layout_test

# --- fmi_seed_api_guards_test (unit: fmi_seed_sa_prefetch max_occ guard) -----
echo "==> fmi_seed_api_guards_test"
(cd "$ROOT" && ./fmi_seed_api_guards_test "$FIXTURES/phix.fa")
echo "OK:   fmi_seed_api_guards_test"

# --- shm pack round-trip (unit: pack/unpack a phiX segment) ------------------
(cd "$HERE" && ./shm_pack_round_trip_test.sh) || fail "shm_pack_round_trip_test"
ok "shm_pack_round_trip_test"

# --- host-registry shm tests ---------------------------------------------------
# Prerequisite skips remain skips. Successful runs may also skip optional legs;
# report their completion and every skipped-leg reason separately.

# THP advice on the attached segment; needs the phiX index built above.
thp_advise() { (cd "$ROOT" && ./shm_thp_advise_test "$FIXTURES/phix.fa"); }
run_or_skip shm_thp_advise_test thp_advise
# End-to-end round-trip (byte-identical SAM with and without shm).
run_or_skip shm_round_trip_test "$HERE/shm_round_trip_test.sh"
# shm --meth flag (parity with mem --meth's c2t-suffix resolution).
run_or_skip shm_meth_test "$HERE/shm_meth_test.sh"
# shm --compact-occ (stage, attach, layout mismatches) against the disk path.
run_or_skip shm_compact_occ_test "$HERE/shm_compact_occ_test.sh"
# A staged index is not used for another index of its basename (content check).
run_or_skip shm_staged_identity_test "$HERE/shm_staged_identity_test.sh"
# The shm small-pages warning (Linux; SKIP elsewhere) against the host's mount.
run_or_skip shm_hugepage_warn_test "$HERE/shm_hugepage_warn_test.sh"

echo "ALL UNIT TESTS PASSED"
