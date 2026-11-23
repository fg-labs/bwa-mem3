#!/usr/bin/env bash
# Regression: cross-read (k,s) SA-interval dedup must be byte-identical to
# no-dedup in EVERY mode. A duplicate (k,s) interval resolves to exactly the
# same coordinates in the same order as its representative, so the memcpy that
# replicates the rep's slot-run is a by-construction identity: off/on/auto must
# produce identical SAM streams (modulo @PG CL, which embeds argv). Checked on a
# dup-rich and a low-dup fixture and on reads from a reference with a planted
# repeat, single- and multi-threaded, by default and under --compat=bwa-mem2.
set -euo pipefail
# The tool under test is a runtime dependency, not harness config: an unset,
# missing, or non-executable BWA_MEM3 means "cannot run here", not a failure.
# Emit SKIP: and exit 0 so it is not misclassified (a nonexistent path would
# later report FAIL: index). The fixture/work-dir vars ARE harness config, so an
# unset one is a FAIL: below.
if [[ -z "${BWA_MEM3:-}" || ! -x "$BWA_MEM3" ]]; then
    echo "SKIP: BWA_MEM3 is unavailable"
    exit 0
fi
# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in KS_DEDUP_PHIX_FA KS_DEDUP_WORK_DIR; do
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
W="$KS_DEDUP_WORK_DIR"
mkdir -p "$W" || fail "create work directory"
cp "$KS_DEDUP_PHIX_FA" "$W/phix.fa" || fail "copy reference"
"$BWA_MEM3" index "$W/phix.fa" > /dev/null 2>&1 || fail "index"
# Reuse the shared dedup fixture generator: N distinct templates, each repeated
# COPIES times. Identical read-pairs carry identical SMEMs and therefore
# identical (k,s) intervals within a chunk -- exactly the cross-read duplicates
# the SA-interval dedup collapses.
"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/dup" 600 8 \
    || fail "generate duplicate fixture" # dup-rich (4800 pairs)
"$HERE/../fixtures/make_dedup_reads.sh" "$W/phix.fa" "$W/uniq" 4800 1 \
    || fail "generate unique fixture" # low-dup  (4800 pairs)
# A unique SMEM whose text position seeding already knows (an SA tag) has its
# coordinate written without a walk and stays out of the (k,s) table. Under
# --compat=bwa-mem2 that holds for every tag at or above the least SA value of a
# sampled row (below it the walk could reach the sentinel row first, which compat
# reports as 0, so such a tag is walked). On phix that is nearly every SMEM in
# both modes, so the two phix fixtures make almost no (k,s) copy (the dup
# fixture's repeats are also collapsed upstream by --dedup-reads).
# rep.fa adds two copies of phix bases 1001-3000 as extra contigs, so reads from
# that stretch have 3-row SMEMs, which carry no tag: the (k,s) copies are made on
# this fixture, in both modes.
awk '/^>/ { next } { s = s $0 }
    END {
        r = substr(s, 1001, 2000)
        print ">phix"
        for (i = 1; i <= length(s); i += 60) print substr(s, i, 60)
        for (k = 1; k <= 2; k++) {
            print ">rep" k
            for (i = 1; i <= length(r); i += 60) print substr(r, i, 60)
        }
    }' "$W/phix.fa" > "$W/rep.fa" || fail "generate repeat reference"
"$BWA_MEM3" index "$W/rep.fa" > /dev/null 2>&1 || fail "index repeat reference"
"$HERE/../fixtures/make_dedup_reads.sh" "$W/rep.fa" "$W/rep" 4800 1 \
    || fail "generate repeat fixture" # reads from the phix contig (4800 pairs)
ref_of() {                            # the reference a fixture's reads come from
    if [[ $1 == "$W/rep" ]]; then echo "$W/rep.fa"; else echo "$W/phix.fa"; fi
}
run() { # run <tag> <mode-env> <threads> <prefix> [mem option]
    local tag=$1 mode=$2 t=$3 p=$4
    BWA3_KS_DEDUP=$mode "$BWA_MEM3" mem "${@:5}" -t "$t" "$(ref_of "$p")" \
        "${p}_1.fq" "${p}_2.fq" 2> "$W/$tag.err" | grep -v '^@PG' > "$W/$tag.sam" \
        || fail "$tag: mem run failed"
    [[ -s "$W/$tag.sam" ]] || fail "$tag: empty output"
}
# Each comparison runs by default and under --compat=bwa-mem2, where a walk that
# reaches the sentinel row reports 0 and an SA tag is used only from that least
# sampled SA value up (a tagged SMEM below it is walked and goes through the
# (k,s) table).
for compat in default bwa-mem2; do
    opt=()
    pre=""
    if [[ $compat != default ]]; then
        opt=(--compat="$compat")
        pre="c_"
    fi
    for t in 1 4; do
        for p in dup uniq rep; do
            run "${pre}off_${p}_t${t}" off "$t" "$W/$p" ${opt[@]+"${opt[@]}"}
            run "${pre}on_${p}_t${t}" on "$t" "$W/$p" ${opt[@]+"${opt[@]}"}
            run "${pre}auto_${p}_t${t}" auto "$t" "$W/$p" ${opt[@]+"${opt[@]}"}
            cmp "$W/${pre}off_${p}_t${t}.sam" "$W/${pre}on_${p}_t${t}.sam" \
                || fail "on!=off  ($p, -t $t, $compat)"
            cmp "$W/${pre}off_${p}_t${t}.sam" "$W/${pre}auto_${p}_t${t}.sam" \
                || fail "auto!=off ($p, -t $t, $compat)"
            ok "byte-identity off==on==auto ($p, -t $t, $compat)"
        done
    done
done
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

# Guard: the (k,s) table must ACTUALLY pair SMEMs of different reads, else the
# byte-identity checks above are vacuously true for its copies. BWA3_KS_DEDUP_STATS
# emits, at exit, `[ks-dedup-stats] total_pos=T distinct_pos=D saved=... table_pos=P`
# from the dedup path only (so both runs below force it on). D < T alone does not
# show a table hit: an SMEM whose rows lie inside the SMEM before it is copied, and
# counted as not distinct, without the table, and within one call that SMEM can
# belong to the read before. P counts only the coordinates copied from a (k,s)
# duplicate. So each fixture runs twice: BWA3_SA_PER_READ=1 resolves one read per
# call, where the table can pair only SMEMs of the same read, and the default
# resolves many reads per call. Both see the same SMEMs (T must be equal); only the
# table pairing SMEMs of different reads can raise P, so the cross-read run must
# copy more coordinates from the table. Both modes are checked on rep. uniq is
# not: its SMEMs are nearly all tagged in both modes, so its table pairs nothing
# across reads. Capture the pipeline status: under
# `set -e`+`pipefail` a bare assignment would abort on the nonzero `mem` exit
# before the guard can fail().
ks_stats() { # ks_stats <prefix> <per-read 0|1> [mem option] -> prints "T D P"
    local out
    if ! out=$(BWA3_SA_PER_READ=$2 BWA3_KS_DEDUP=on BWA3_KS_DEDUP_STATS=1 \
        "$BWA_MEM3" mem "${@:3}" -t 1 "$(ref_of "$1")" "$1_1.fq" "$1_2.fq" 2>&1 > /dev/null); then
        fail "ks-dedup-stats run failed ($1, per-read $2)"
    fi
    out=$(grep 'ks-dedup-stats' <<< "$out") || fail "no ks-dedup-stats line ($1, per-read $2)"
    echo "$(sed -n 's/.*total_pos=\([0-9]*\).*/\1/p' <<< "$out") $(sed -n 's/.*distinct_pos=\([0-9]*\).*/\1/p' <<< "$out") $(sed -n 's/.*table_pos=\([0-9]*\).*/\1/p' <<< "$out")"
}
for leg in "rep default" "rep bwa-mem2"; do
    read -r p compat <<< "$leg"
    opt=()
    [[ $compat == default ]] || opt=(--compat="$compat")
    # ks_stats runs in a command substitution, so its fail() ends only that
    # subshell: exit here too.
    sx=$(ks_stats "$W/$p" 0 ${opt[@]+"${opt[@]}"}) || exit 1
    sp=$(ks_stats "$W/$p" 1 ${opt[@]+"${opt[@]}"}) || exit 1
    read -r tx dx px <<< "$sx"
    read -r tp dp pp <<< "$sp"
    [[ "${tx:-0}" -gt 0 ]] || fail "dedup path not exercised ($p, $compat: total_pos=${tx:-0})"
    [[ "$tx" == "$tp" ]] || fail "total_pos differs between one read per call ($tp) and many ($tx) ($p, $compat)"
    [[ "${px:-0}" -gt "${pp:-0}" ]] \
        || fail "the (k,s) table paired no SMEMs of different reads ($p, $compat: table_pos ${px:-0} with many reads per call, ${pp:-0} with one); fixture is vacuous"
    ok "(k,s) table pairs SMEMs across reads ($p, $compat: table_pos $px > $pp; distinct_pos $dx, $dp of $tx)"
done

# CLI flags: --ks-dedup must mirror the env, flag wins over env, bad values fatal.
"$BWA_MEM3" mem -t 1 --ks-dedup on "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" 2> /dev/null \
    | grep -v '^@PG' > "$W/cli_on.sam" || fail "--ks-dedup on run failed"
cmp "$W/off_dup_t1.sam" "$W/cli_on.sam" || fail "--ks-dedup on != off (byte-identity)"
# Flag wins over env, observably: with the env asking for 'off' and the flag for
# 'on', the dedup path must still run (stats emit only from that path, so
# total_pos>0 discriminates the winner -- a plain cmp is vacuous here because
# output is byte-identical in every mode).
prec_tot=""
if ! prec_tot=$(BWA3_KS_DEDUP=off BWA3_KS_DEDUP_STATS=1 "$BWA_MEM3" mem -t 1 --ks-dedup on \
    "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" 2>&1 > /dev/null \
    | sed -n 's/.*total_pos=\([0-9]*\).*/\1/p'); then
    fail "flag/env precedence run failed"
fi
[[ "${prec_tot:-0}" -gt 0 ]] || fail "flag/env precedence: --ks-dedup on did not win over BWA3_KS_DEDUP=off"
# The flag also short-circuits env MODE parsing entirely: an invalid env value must not be fatal.
BWA3_KS_DEDUP=bogus "$BWA_MEM3" mem -t 1 --ks-dedup on "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" \
    2> /dev/null | grep -v '^@PG' > "$W/cli_prec.sam" || fail "flag-over-env run failed"
cmp "$W/off_dup_t1.sam" "$W/cli_prec.sam" || fail "flag/env precedence output mismatch"
if "$BWA_MEM3" mem --ks-dedup bogus "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/bogus.err"; then
    fail "--ks-dedup bogus should be fatal"
fi
grep -q "expected off|on|auto" "$W/bogus.err" || fail "--ks-dedup bogus: wrong error"
# An explicit-but-empty CLI value must be fatal, NOT silently inherit the env.
if BWA3_KS_DEDUP=on "$BWA_MEM3" mem --ks-dedup= "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" \
    > /dev/null 2> "$W/empty.err"; then
    fail "--ks-dedup= (empty) should be fatal"
fi
grep -q "expected off|on|auto" "$W/empty.err" || fail "--ks-dedup= empty: wrong error"
# The env-only expert knobs must full-string parse, not take a leading prefix:
# atof("2x")==2.0 and atoll("12M")==12 both slip past a bare sign check and
# silently mis-configure the controller. A trailing-junk value must be fatal.
if BWA3_KS_DEDUP_Z=2x "$BWA_MEM3" mem "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/z.err"; then
    fail "BWA3_KS_DEDUP_Z=2x should be fatal"
fi
grep -q "BWA3_KS_DEDUP_Z" "$W/z.err" || fail "BWA3_KS_DEDUP_Z=2x: wrong error"
if BWA3_KS_DEDUP_REPROBE=12M "$BWA_MEM3" mem "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/rp.err"; then
    fail "BWA3_KS_DEDUP_REPROBE=12M should be fatal"
fi
grep -q "BWA3_KS_DEDUP_REPROBE" "$W/rp.err" || fail "BWA3_KS_DEDUP_REPROBE=12M: wrong error"
# Explicit-but-empty env values must be fatal, NOT silently inherit the default.
if BWA3_KS_DEDUP='' "$BWA_MEM3" mem "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/me.err"; then
    fail "BWA3_KS_DEDUP= (empty) should be fatal"
fi
grep -q "expected off|on|auto" "$W/me.err" || fail "BWA3_KS_DEDUP= empty: wrong error"
if BWA3_KS_DEDUP_Z='' "$BWA_MEM3" mem "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/ze.err"; then
    fail "BWA3_KS_DEDUP_Z= (empty) should be fatal"
fi
grep -q "BWA3_KS_DEDUP_Z" "$W/ze.err" || fail "BWA3_KS_DEDUP_Z= empty: wrong error"
if BWA3_KS_DEDUP_REPROBE='' "$BWA_MEM3" mem "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" > /dev/null 2> "$W/re.err"; then
    fail "BWA3_KS_DEDUP_REPROBE= (empty) should be fatal"
fi
grep -q "BWA3_KS_DEDUP_REPROBE" "$W/re.err" || fail "BWA3_KS_DEDUP_REPROBE= empty: wrong error"
# The override exception: a non-empty --ks-dedup must still win over an empty
# BWA3_KS_DEDUP= (the empty env is ignored, not fatal, when the flag is set).
BWA3_KS_DEDUP='' "$BWA_MEM3" mem -t 1 --ks-dedup on "$W/phix.fa" "$W/dup_1.fq" "$W/dup_2.fq" \
    2> /dev/null | grep -v '^@PG' > "$W/cli_over_empty.sam" || fail "--ks-dedup on over empty env failed"
cmp "$W/off_dup_t1.sam" "$W/cli_over_empty.sam" || fail "--ks-dedup on over empty env: output mismatch"
# `mem` with no args exits non-zero after printing usage() to stderr; under
# `set -o pipefail` a direct `... | grep -q` would fail the pipeline on that
# exit code even when grep matches, so capture first (matches the
# all_tiers_parity.sh / cohort_slice_identity.sh `|| true` house pattern).
USAGE_OUT="$("$BWA_MEM3" mem 2>&1 || true)"
grep -q -- '--ks-dedup STR' <<< "$USAGE_OUT" || fail "usage() missing --ks-dedup"
ok "CLI flags (--ks-dedup / precedence / validation / usage)"
