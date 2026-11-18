#!/usr/bin/env bash
# Regression: extension-DP job dedup must be byte-identical to no-dedup in
# EVERY mode. The dedup wrapper reuses a scored result only after a full
# byte-compare of (target, query, h0), so off/on/auto must produce identical
# SAM streams (modulo @PG CL, which embeds argv). Checked on a dup-rich and a
# low-dup fixture, single- and multi-threaded.
set -euo pipefail
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 DEDUP_PHIX_FA DEDUP_WORK_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done
HERE="$(cd "$(dirname "$0")" && pwd)"
fail() {
    echo "FAIL: $*" >&2
    exit 1
}
ok() { echo "PASS: $*"; }
W="$DEDUP_WORK_DIR"
mkdir -p "$W" || fail "create work directory"
cp "$DEDUP_PHIX_FA" "$W/phix.fa" || fail "copy reference"
"$BWA_MEM3" index "$W/phix.fa" > /dev/null 2>&1 || fail "index"
"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/dup" 600 8 \
    || fail "generate duplicate fixture" # dup-rich (4800 pairs)
"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/uniq" 4800 1 \
    || fail "generate unique fixture" # low-dup  (4800 pairs)
run() {                               # run <tag> <mode-env|""=unset> <threads> <prefix>
    local tag=$1 mode=$2 t=$3 p=$4
    local -a env_args=(-u BWAMEM3_DEDUP)
    [[ -n "$mode" ]] && env_args=(BWAMEM3_DEDUP="$mode")
    env "${env_args[@]}" "$BWA_MEM3" mem -t "$t" "$W/phix.fa" \
        "${p}_1.fq" "${p}_2.fq" 2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" \
        || fail "$tag: mem run failed"
    [[ -s "$W/$tag.sam" ]] || fail "$tag: empty output"
}
for t in 1 4; do
    for p in dup uniq; do
        run "off_${p}_t${t}" off "$t" "$W/$p"
        run "on_${p}_t${t}" on "$t" "$W/$p"
        run "auto_${p}_t${t}" auto "$t" "$W/$p"
        run "dflt_${p}_t${t}" "" "$t" "$W/$p"
        cmp "$W/off_${p}_t${t}.sam" "$W/on_${p}_t${t}.sam" || fail "on!=off  ($p, -t $t)"
        cmp "$W/off_${p}_t${t}.sam" "$W/auto_${p}_t${t}.sam" || fail "auto!=off ($p, -t $t)"
        cmp "$W/off_${p}_t${t}.sam" "$W/dflt_${p}_t${t}.sam" || fail "default!=off ($p, -t $t)"
        ok "byte-identity off==on==auto==default ($p, -t $t)"
    done
done
# Extension pooling (BWA3_XBATCH_EXT): a work item of several blocks hands each
# banded-SW call the jobs of several blocks, so the dedup groups (and the repeats
# moved out of and back into the pair array) span blocks. Every pooling width must
# give the same output with dedup on and off.
for x in 1 4; do
    for mode in off on; do
        BWA3_XBATCH_EXT="$x" BWAMEM3_DEDUP="$mode" "$BWA_MEM3" mem -t 4 "$W/phix.fa" \
            "$W/dup_1.fq" "$W/dup_2.fq" 2> "$W/xb${x}_${mode}.err" \
            | grep -v '^@PG' > "$W/xb${x}_${mode}.sam" || fail "xbatch $x dedup $mode: mem run failed"
        cmp "$W/off_dup_t4.sam" "$W/xb${x}_${mode}.sam" || fail "xbatch $x dedup $mode != off"
    done
done
ok "byte-identity with extension pooling (BWA3_XBATCH_EXT 1 and 4, dedup off and on)"
# Near repeats: the dup-rich fixture with one base changed in the middle of each mate
# of every odd repeat r (position 60 + 4r of mate 1, 50 + 4r of mate 2; the even
# repeats stay exact copies). A window's odd repeats then present extension jobs that
# are near but not exact copies of each other, while the even repeats keep real
# duplicates in the batch. Dedup on must match off, and the candidate counters must
# be consistent. The fingerprint reads every byte of these short jobs (97 bp reads),
# so near copies do not collide; jobs that differ only
# in the middle of a long sequence are covered by the unit test
# (test_bandedswa_lane_indep.cpp). Whole-pair memoization (--dedup-reads, auto by
# default) would align each exact repeat once, leaving no repeated extension job for
# the dedup (candidate_matches 0), so it is turned off here.
for m in 1 2; do
    awk -v mate="$m" '
        NR % 4 == 1 { r = substr($0, 11, 2) + 0 }
        NR % 4 == 2 && r % 2 == 1 {
            pos = (mate == 1 ? 60 : 50) + 4 * r
            c = substr($0, pos, 1)
            d = (c == "A") ? "C" : (c == "C") ? "G" : (c == "G") ? "T" : "A"
            $0 = substr($0, 1, pos - 1) d substr($0, pos + 1)
        }
        { print }
    ' "$W/dup_${m}.fq" > "$W/near_${m}.fq" || fail "generate near-repeat fixture (mate $m)"
done
for mode in off on; do
    BWAMEM3_DEDUP="$mode" BWAMEM3_DEDUP_STATS=1 "$BWA_MEM3" mem -t 4 --dedup-reads off "$W/phix.fa" \
        "$W/near_1.fq" "$W/near_2.fq" 2> "$W/near_${mode}.err" \
        | grep -v '^@PG' > "$W/near_${mode}.sam" || fail "near repeats, dedup $mode: mem run failed"
    [[ -s "$W/near_${mode}.sam" ]] || fail "near repeats, dedup $mode: empty output"
done
cmp "$W/near_off.sam" "$W/near_on.sam" || fail "near repeats: dedup on != off"
# The stats line counts the byte-compared candidates and how many were the same job.
nc=$(sed -n 's/^\[dedup-stats\].* candidates=\([0-9]*\) candidate_matches=\([0-9]*\).*/\1 \2/p' \
    "$W/near_on.err")
[[ -n "$nc" ]] || fail "near repeats: no candidates= / candidate_matches= in [dedup-stats]"
read -r n_cand n_eq <<< "$nc"
[[ "$n_cand" -ge "$n_eq" && "$n_eq" -gt 0 ]] || fail "near repeats: candidates=$n_cand candidate_matches=$n_eq"
ok "byte-identity on near repeats (candidates=$n_cand, matches=$n_eq)"
# line-count sanity: every input pair produced >=2 alignment records.
# grep -vc returns 1 for zero non-header lines (header-only SAM) and >1 on a real
# read error; under `set -e` the bare assignment would abort before fail() could
# report. Capture the status so header-only yields n=0 (which then trips the
# <9600 guard with a diagnostic) while a genuine grep read error still fails loud.
rc=0
n=$(grep -vc '^@' "$W/off_dup_t1.sam") || rc=$?
[[ "$rc" -gt 1 ]] && fail "off_dup_t1.sam: grep read error (status $rc)"
[[ "$n" -ge 9600 ]] || fail "record count $n < 9600"
ok "record-count sanity ($n records)"

# Guard: the dedup path must ACTUALLY be exercised. The fixture's 3 bp deletion
# forces gapped extension so reads reach banded SW; if that ever regresses to an
# exact-substring / ungapped-fast-path fixture, total_jobs would be 0 and the
# byte-identity checks above would be vacuously true. Assert it is non-zero.
# Capture the pipeline status: under `set -e` + `pipefail` a bare `tj=$(...)`
# assignment would abort the whole script on a nonzero `mem` exit, before the
# guard below can call fail().
tj=""
if ! tj=$(BWAMEM3_DEDUP=on BWAMEM3_DEDUP_STATS=1 "$BWA_MEM3" mem -t 1 "$W/phix.fa" \
    "$W/dup_1.fq" "$W/dup_2.fq" 2>&1 > /dev/null \
    | awk -F'total_jobs=' '/dedup-stats/{split($2,a," "); print a[1]}'); then
    fail "dedup-stats run failed"
fi
[[ "${tj:-0}" -gt 0 ]] || fail "dedup path not exercised (total_jobs=${tj:-0}); fixture is vacuous"
ok "dedup path exercised (${tj} banded-SW jobs deduped)"

# The default mode is auto on every architecture. Stats are emitted only from the
# dedup path (off -> total_jobs=0), and only auto prints a `[dedup-auto]` latch line;
# a tiny BWAMEM3_DEDUP_Z makes it latch at the first look (24 batches). One block per
# extension work item (BWA3_XBATCH_EXT=1) gives this small fixture those 24 batches on
# every host: the wider x86 default pools it into fewer.
if ! env -u BWAMEM3_DEDUP BWA3_XBATCH_EXT=1 BWAMEM3_DEDUP_STATS=1 BWAMEM3_DEDUP_Z=0.000001 "$BWA_MEM3" mem -t 1 \
    "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" 2> "$W/dflt.err" > /dev/null; then
    fail "default-mode run failed"
fi
dj=$(awk -F'total_jobs=' '/dedup-stats/{split($2,a," "); print a[1]}' "$W/dflt.err")
grep -q '^\[dedup-auto\]' "$W/dflt.err" || fail "default should be auto (no [dedup-auto] line)"
[[ "${dj:-0}" -gt 0 ]] || fail "default should be auto (total_jobs=${dj:-0})"
ok "default is auto ($(uname -m))"

# CLI flags: --dedup must mirror the env, flag wins over env, bad values fatal
"$BWA_MEM3" mem -t 1 --dedup on "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" 2> /dev/null \
    | grep -v '^@PG' > "$W/cli_on.sam" || fail "--dedup on run failed"
cmp "$W/off_dup_t1.sam" "$W/cli_on.sam" || fail "--dedup on != off (byte-identity)"
# Flag wins over env, observably: with the env asking for 'off' and the flag for
# 'on', the dedup path must still run (stats are emitted only from that path, so
# total_jobs>0 discriminates the winner -- a plain cmp is vacuous here because
# output is byte-identical in every mode).
prec_jobs=""
if ! prec_jobs=$(BWAMEM3_DEDUP=off BWAMEM3_DEDUP_STATS=1 "$BWA_MEM3" mem -t 1 --dedup on \
    "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" 2>&1 > /dev/null \
    | awk -F'total_jobs=' '/dedup-stats/{split($2,a," "); print a[1]}'); then
    fail "flag/env precedence run failed"
fi
[[ "${prec_jobs:-0}" -gt 0 ]] || fail "flag/env precedence: --dedup on did not win over BWAMEM3_DEDUP=off"
# The flag also short-circuits env MODE parsing entirely: an invalid env value must not be fatal.
BWAMEM3_DEDUP=bogus "$BWA_MEM3" mem -t 1 --dedup on "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" \
    2> /dev/null | grep -v '^@PG' > "$W/cli_prec.sam" || fail "flag-over-env run failed"
cmp "$W/off_dup_t1.sam" "$W/cli_prec.sam" || fail "flag/env precedence output mismatch"
if "$BWA_MEM3" mem --dedup bogus "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/bogus.err"; then
    fail "--dedup bogus should be fatal"
fi
grep -q "expected off|on|auto" "$W/bogus.err" || fail "--dedup bogus: wrong error"
# An explicit-but-empty CLI value must be fatal, NOT silently inherit the env.
# With BWAMEM3_DEDUP=on set, `--dedup=` would otherwise fall through to the env
# in mem_dedup_configure() (which treats an empty mode_arg as absent); assert it
# still exits non-zero.
if BWAMEM3_DEDUP=on "$BWA_MEM3" mem --dedup= "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" \
    > /dev/null 2> "$W/empty.err"; then
    fail "--dedup= (empty) should be fatal"
fi
grep -q "expected off|on|auto" "$W/empty.err" || fail "--dedup= empty: wrong error"
# The env-only expert knobs must full-string parse, not take a leading prefix:
# atof("2x")==2.0 and atoll("12M")==12 both slip past a bare sign check and
# silently mis-configure the controller. A trailing-junk value must be fatal.
if BWAMEM3_DEDUP_Z=2x "$BWA_MEM3" mem "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/z.err"; then
    fail "BWAMEM3_DEDUP_Z=2x should be fatal"
fi
grep -q "BWAMEM3_DEDUP_Z" "$W/z.err" || fail "BWAMEM3_DEDUP_Z=2x: wrong error"
if BWAMEM3_DEDUP_REPROBE=12M "$BWA_MEM3" mem "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/rp.err"; then
    fail "BWAMEM3_DEDUP_REPROBE=12M should be fatal"
fi
grep -q "BWAMEM3_DEDUP_REPROBE" "$W/rp.err" || fail "BWAMEM3_DEDUP_REPROBE=12M: wrong error"
# An unrecognized or empty BWAMEM3_DEDUP warns and the default applies (output
# unchanged). The SAM cannot tell the modes apart, so the run also takes the
# default-mode check's stats: auto, and only auto, prints a `[dedup-auto]` line and
# runs dedup jobs. The expert knobs below stay fatal on an empty value: a bare
# `if (getenv(x) && *x)` guard would treat them as absent and hide a cleared variable.
for bad in bogus ''; do
    BWAMEM3_DEDUP="$bad" BWA3_XBATCH_EXT=1 BWAMEM3_DEDUP_STATS=1 BWAMEM3_DEDUP_Z=0.000001 \
        "$BWA_MEM3" mem -t 1 "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" \
        2> "$W/me.err" | grep -v '^@PG' > "$W/me.sam" || fail "BWAMEM3_DEDUP='$bad' run failed"
    grep -q "BWAMEM3_DEDUP: expected off|on|auto.*using the default" "$W/me.err" \
        || fail "BWAMEM3_DEDUP='$bad': no warning"
    cmp "$W/off_dup_t1.sam" "$W/me.sam" || fail "BWAMEM3_DEDUP='$bad': output mismatch"
    bj=$(awk -F'total_jobs=' '/dedup-stats/{split($2,a," "); print a[1]}' "$W/me.err")
    grep -q '^\[dedup-auto\]' "$W/me.err" && [[ "${bj:-0}" -gt 0 ]] \
        || fail "BWAMEM3_DEDUP='$bad': the default (auto) did not apply (total_jobs=${bj:-0})"
done
ok "bad or empty BWAMEM3_DEDUP warns and uses the default"
if BWAMEM3_DEDUP_Z='' "$BWA_MEM3" mem "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/ze.err"; then
    fail "BWAMEM3_DEDUP_Z= (empty) should be fatal"
fi
grep -q "BWAMEM3_DEDUP_Z" "$W/ze.err" || fail "BWAMEM3_DEDUP_Z= empty: wrong error"
if BWAMEM3_DEDUP_REPROBE='' "$BWA_MEM3" mem "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/re.err"; then
    fail "BWAMEM3_DEDUP_REPROBE= (empty) should be fatal"
fi
grep -q "BWAMEM3_DEDUP_REPROBE" "$W/re.err" || fail "BWAMEM3_DEDUP_REPROBE= empty: wrong error"
# The override exception: a non-empty --dedup must still win over an empty
# BWAMEM3_DEDUP= (the empty env is ignored, not fatal, when the flag is set).
BWAMEM3_DEDUP='' "$BWA_MEM3" mem -t 1 --dedup on "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" \
    2> /dev/null | grep -v '^@PG' > "$W/cli_over_empty.sam" || fail "--dedup on over empty env failed"
cmp "$W/off_dup_t1.sam" "$W/cli_over_empty.sam" || fail "--dedup on over empty env: output mismatch"
# `mem` with no args exits non-zero after printing usage() to stderr; under
# `set -o pipefail` a direct `... | grep -q` would fail the pipeline on that
# exit code even when grep matches, so capture first (matches the
# all_tiers_parity.sh / cohort_slice_identity.sh `|| true` house pattern).
USAGE_OUT="$("$BWA_MEM3" mem 2>&1 || true)"
grep -q -- '--dedup STR' <<< "$USAGE_OUT" || fail "usage() missing --dedup"
ok "CLI flags (--dedup / precedence / validation / usage)"
