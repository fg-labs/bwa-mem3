#!/usr/bin/env bash
# test/regression/mimalloc_purge_delay.sh
#
# Regression: `bwa-mem3 mem` and `aln` turn off mimalloc's page purging by default
# (purge_delay = -1), an explicit MIMALLOC_PURGE_DELAY still wins, a value
# mimalloc cannot parse is reported rather than silently dropped, and the
# setting never changes the alignments.
#
# mimalloc v3 decommits freed pages after `purge_delay` ms (1000 by default).
# Both aligners free and reallocate large per-batch buffers every batch, so
# that purge turns buffer reuse into repeated page faults and system time;
# both default it to -1 (never purge) through
# mi_option_set_default, which yields to a value mimalloc already read from
# the environment. The `[M::main] mimalloc purge delay: <N> ms` stderr line
# reports the value in effect (read back with mi_option_get after the default
# is applied), which is what the checks below observe.
#
# Checks, in the order they run:
#   1. `index` does not print the purge-delay line. This shows the aligners'
#      reporting path is not reached from `index`; it cannot show that the
#      mi_option_set_default call itself stays in the alignment branches, since a
#      moved call would print nothing either.
#   2. default `mem` runs with purge delay -1
#   3. MIMALLOC_PURGE_DELAY=250 overrides it to 250, and so do the legacy
#      alias MIMALLOC_RESET_DELAY=250 and the lower-case spelling
#      mimalloc_purge_delay=250 (bwa-mem3 reads the same names for its
#      warning, so the two must agree)
#   4. an unparseable value (`1s`) falls back to -1 WITH a `[W::main]`
#      warning naming it, including under a lower-case variable name (mimalloc
#      matches names case-insensitively), while an explicit -1 and a boolean
#      word mimalloc does accept (`off` -> 0) produce no warning
#   5. the SAM is byte-identical between the default (never purge) and
#      MIMALLOC_PURGE_DELAY=0 (purge immediately, the opposite extreme), over
#      several batches (`-K`), so buffers really are freed and reused between
#      batches in both arms
#   6. per-batch purging (BWA3_BATCH_PURGE=1 and 2, reported once on stderr)
#      gives the same SAM over several batches; BWA3_BATCH_PURGE=0 and an
#      explicit MIMALLOC_PURGE_DELAY (any case, or MIMALLOC_RESET_DELAY) turn it
#      off; paired-end reads take the default every-2nd-batch purge on aarch64
#      Linux and no purge elsewhere; bad values are rejected
#   7. `aln` has the same default, overrides and warnings, direct `aln --help`
#      skips the setup, and its SAM is byte-identical between purge delay -1 and
#      0 over at least two of its fixed 0x40000-read batches (a generated
#      FASTQ of distinct reads one past that size), so its per-batch buffers are
#      freed and reused in both arms
#
# A binary built with USE_MIMALLOC=0, or one whose mimalloc does not override
# malloc, has no purge delay to set: the script reports SKIP, unless
# PURGE_MIMALLOC_REQUIRED is set, in which case it FAILs. CI sets it for the
# canonical build, which must run on mimalloc, so losing the malloc override
# there cannot pass as a skip.
#
# Fixture (deterministic, no PRNG): single-end reads sliced from the committed
# phix.fa, plus, for check 7, a larger FASTQ of distinct phix reads generated
# with awk.
#
# Inputs (env vars):
#   BWA_MEM3         — path to the bwa-mem3 binary under test
#   PURGE_PHIX_FA    — path to test/fixtures/phix.fa (the reference source)
#   PURGE_MIMALLOC_REQUIRED — optional; when non-empty, a binary that does not
#                      run on mimalloc is a FAIL rather than a SKIP
#   PURGE_WORK_DIR   — parent directory for fixture-private intermediates; each
#                      invocation works in its own subdirectory, removed on exit

set -euo pipefail

# Checked explicitly rather than with ${VAR:?}, which exits with a bare shell
# error (and before any ERR trap runs), so the failure would carry no FAIL: line.
for v in BWA_MEM3 PURGE_PHIX_FA PURGE_WORK_DIR; do
    if [[ -z ${!v:-} ]]; then
        echo "FAIL: $v must be set" >&2
        exit 1
    fi
done

# The checks below are about the defaults, so a caller's own setting must not
# leak into the "default" runs. mimalloc matches these names case-insensitively,
# so clear both spellings. Clear per-batch purge and its align-item default
# (BWA3_XBATCH_EXT) too; BWA3_XBATCH_SAM is cleared only to isolate SAM item sizing.
unset MIMALLOC_PURGE_DELAY MIMALLOC_RESET_DELAY mimalloc_purge_delay mimalloc_reset_delay \
    BWA3_BATCH_PURGE BWA3_XBATCH_EXT BWA3_XBATCH_SAM

# Captured before grepping: piping `version` into `grep -q` would turn a crashing
# binary (or a SIGPIPE under pipefail) into a SKIP rather than a FAIL.
if ! version_out="$("$BWA_MEM3" version 2>&1)"; then
    echo "FAIL: $BWA_MEM3 version exited nonzero" >&2
    printf '%s\n' "$version_out" >&2
    exit 1
fi
if ! grep -Eq '^mimalloc [0-9]+\.[0-9]+\.[0-9]+ \(active\)$' <<< "$version_out"; then
    if [[ -n ${PURGE_MIMALLOC_REQUIRED:-} ]]; then
        echo "FAIL: PURGE_MIMALLOC_REQUIRED is set but $BWA_MEM3 does not run on mimalloc" >&2
        printf '%s\n' "$version_out" >&2
        exit 1
    fi
    echo "SKIP: $BWA_MEM3 does not run on mimalloc; no purge delay to check"
    exit 0
fi

# A private subdirectory per invocation, so concurrent runs sharing
# PURGE_WORK_DIR never read each other's reads, logs or SAMs.
mkdir -p "$PURGE_WORK_DIR"
PURGE_WORK_DIR="$(mktemp -d "$PURGE_WORK_DIR/run.XXXXXX")"
trap 'rm -rf "$PURGE_WORK_DIR"' EXIT

ref="$PURGE_WORK_DIR/phix.fa"
cp "$PURGE_PHIX_FA" "$ref"

# --- Build a single-end FASTQ by slicing phix (deterministic, no PRNG). ---
seq="$(grep -v '^>' "$ref" | tr -d '\n' | tr 'acgt' 'ACGT')"
fq="$PURGE_WORK_DIR/reads.fq"
: > "$fq"
L=100
q="$(printf 'I%.0s' $(seq 1 "$L"))"
n_reads=0
for off in $(seq 0 150 5200); do
    s="${seq:$off:$L}"
    [ "${#s}" -eq "$L" ] || continue
    printf '@read%d\n%s\n+\n%s\n' "$n_reads" "$s" "$q" >> "$fq"
    n_reads=$((n_reads + 1))
done
if [ "$n_reads" -lt 10 ]; then
    echo "FAIL: fixture built only $n_reads reads (phix slicing regression?)" >&2
    exit 1
fi

# --- Check 1: `index` does not reach the aligners' reporting path. ---
index_log="$PURGE_WORK_DIR/index.log"
if ! "$BWA_MEM3" index "$ref" > "$index_log" 2>&1; then
    echo "FAIL: bwa-mem3 index exited nonzero" >&2
    cat "$index_log" >&2
    exit 1
fi
if grep -q 'mimalloc purge delay' "$index_log"; then
    echo "FAIL: \`index\` reports a mimalloc purge delay; the default is meant for the aligners only" >&2
    cat "$index_log" >&2
    exit 1
fi

# run_bwa SUBCOMMAND NAME FASTQ [VAR=VALUE ...] [-- ARG ...]
# Run `bwa-mem3 SUBCOMMAND` on FASTQ with the given environment assignments and
# extra arguments, writing the SAM to NAME.sam and stderr to NAME.log. Exits on a
# nonzero status. The `--` keeps the two lists apart: assignments go to `env`,
# arguments to the subcommand.
run_bwa() {
    local sub="$1" name="$2" reads="$3"
    shift 3
    local -a env_args=() sub_args=()
    while (($# > 0)) && [ "$1" != "--" ]; do
        env_args+=("$1")
        shift
    done
    if (($# > 0)); then
        shift
        sub_args=("$@")
    fi
    if ! env ${env_args[@]+"${env_args[@]}"} "$BWA_MEM3" "$sub" ${sub_args[@]+"${sub_args[@]}"} "$ref" "$reads" \
        > "$PURGE_WORK_DIR/$name.sam" 2> "$PURGE_WORK_DIR/$name.log"; then
        echo "FAIL: bwa-mem3 $sub ($name) exited nonzero" >&2
        cat "$PURGE_WORK_DIR/$name.log" >&2
        exit 1
    fi
}

# run_mem NAME [VAR=VALUE ...] [-- MEM_ARG ...]: `mem` on the small fixture.
run_mem() {
    local name="$1"
    shift
    run_bwa mem "$name" "$fq" "$@"
}

# Assert that run $1 reported purge delay $2.
expect_delay() {
    local name="$1" want="$2" got
    got="$(sed -nE 's/^\[M::main\] mimalloc purge delay: (-?[0-9]+) ms.*/\1/p' "$PURGE_WORK_DIR/$name.log")"
    if [ "$got" != "$want" ]; then
        echo "FAIL: $name: expected purge delay '$want', got '${got:-<no line>}'" >&2
        cat "$PURGE_WORK_DIR/$name.log" >&2
        exit 1
    fi
    echo "ok: $name runs with purge delay $want"
}

# Assert that run $1 did (want=yes) or did not (want=no) warn about an ignored
# purge-delay variable.
expect_warning() {
    local name="$1" want="$2" have=no
    if grep -qi '^\[W::main\] ignoring MIMALLOC_' "$PURGE_WORK_DIR/$name.log"; then
        have=yes
    fi
    if [ "$have" != "$want" ]; then
        echo "FAIL: $name: expected ignored-value warning: $want, got: $have" >&2
        cat "$PURGE_WORK_DIR/$name.log" >&2
        exit 1
    fi
}

# --- Check 2: mem's default. ---
run_mem default
expect_delay default -1
expect_warning default no

# --- Check 3: both environment names override it. ---
run_mem env_override MIMALLOC_PURGE_DELAY=250
expect_delay env_override 250
expect_warning env_override no
run_mem legacy_override MIMALLOC_RESET_DELAY=250
expect_delay legacy_override 250
expect_warning legacy_override no
run_mem lowercase_override mimalloc_purge_delay=250
expect_delay lowercase_override 250
expect_warning lowercase_override no

# --- Check 4: values mimalloc cannot parse are reported, not silently dropped. ---
run_mem malformed MIMALLOC_PURGE_DELAY=1s
expect_delay malformed -1
expect_warning malformed yes
if ! grep -q "MIMALLOC_PURGE_DELAY='1s'" "$PURGE_WORK_DIR/malformed.log"; then
    echo "FAIL: malformed: the warning does not name the ignored value" >&2
    cat "$PURGE_WORK_DIR/malformed.log" >&2
    exit 1
fi
run_mem legacy_malformed MIMALLOC_RESET_DELAY=1s
expect_delay legacy_malformed -1
expect_warning legacy_malformed yes
# mimalloc matches the name case-insensitively, so it reads (and drops) this too.
run_mem lowercase_malformed mimalloc_purge_delay=1s
expect_delay lowercase_malformed -1
expect_warning lowercase_malformed yes
if ! grep -q "mimalloc_purge_delay='1s'" "$PURGE_WORK_DIR/lowercase_malformed.log"; then
    echo "FAIL: lowercase_malformed: the warning does not name the variable as spelled" >&2
    cat "$PURGE_WORK_DIR/lowercase_malformed.log" >&2
    exit 1
fi
run_mem explicit_never MIMALLOC_PURGE_DELAY=-1
expect_delay explicit_never -1
expect_warning explicit_never no
run_mem boolean_word MIMALLOC_PURGE_DELAY=off
expect_delay boolean_word 0
expect_warning boolean_word no

# --- Check 5: the purge setting never changes the alignments. ---
# A small -K splits the fixture into several batches, so each arm frees the
# per-batch buffers and allocates them again; one batch would never exercise
# the reuse this default exists for.
batch_args=(-K 1000)
run_mem batched_never -- "${batch_args[@]}"
expect_delay batched_never -1
run_mem batched_purge_now MIMALLOC_PURGE_DELAY=0 -- "${batch_args[@]}"
expect_delay batched_purge_now 0
n_batches="$(grep -c 'Processed' "$PURGE_WORK_DIR/batched_never.log" || true)"
if [ "$n_batches" -lt 2 ]; then
    echo "FAIL: -K ${batch_args[1]} gave $n_batches batch(es); the identity check needs several" >&2
    cat "$PURGE_WORK_DIR/batched_never.log" >&2
    exit 1
fi
if [ "$(grep -vc '^@' "$PURGE_WORK_DIR/batched_never.sam")" -ne "$n_reads" ]; then
    echo "FAIL: batched run emitted the wrong number of records for $n_reads reads" >&2
    exit 1
fi
if ! diff -u "$PURGE_WORK_DIR/batched_never.sam" "$PURGE_WORK_DIR/batched_purge_now.sam" > "$PURGE_WORK_DIR/purge.diff"; then
    echo "FAIL: SAM differs between purge delay -1 and 0:" >&2
    head -40 "$PURGE_WORK_DIR/purge.diff" >&2
    exit 1
fi
echo "ok: SAM byte-identical between purge delay -1 and 0 over $n_batches batches"

# --- Check 6: per-batch purging (BWA3_BATCH_PURGE) never changes the alignments. ---
# BWA3_BATCH_PURGE=N returns freed pages after every Nth batch on any input (the
# default only turns it on for aarch64 small-reference pooling, which these
# single-end reads never use). It reports itself once on stderr, which is how the
# runs below show it really ran; an explicit MIMALLOC_PURGE_DELAY switches it off.
purge_line='returning freed heap pages to the OS every'
expect_batch_purge() {
    local name="$1" want="$2" got
    got="$(sed -nE "s/^\[M::mem_batch_purge_setup\] $purge_line ([0-9]+) batch.*/\1/p" "$PURGE_WORK_DIR/$name.log")"
    if [ "$got" != "$want" ]; then
        echo "FAIL: $name: expected per-batch purge every '${want:-<off>}', got '${got:-<off>}'" >&2
        cat "$PURGE_WORK_DIR/$name.log" >&2
        exit 1
    fi
}
expect_batch_purge batched_never ""
for every in 1 2; do
    run_mem "batch_purge_$every" BWA3_BATCH_PURGE=$every -- "${batch_args[@]}"
    expect_batch_purge "batch_purge_$every" "$every"
    expect_delay "batch_purge_$every" -1
    if ! diff -u "$PURGE_WORK_DIR/batched_never.sam" "$PURGE_WORK_DIR/batch_purge_$every.sam" > "$PURGE_WORK_DIR/batch_purge.diff"; then
        echo "FAIL: SAM differs between no per-batch purge and BWA3_BATCH_PURGE=$every:" >&2
        head -40 "$PURGE_WORK_DIR/batch_purge.diff" >&2
        exit 1
    fi
done
run_mem batch_purge_off BWA3_BATCH_PURGE=0 -- "${batch_args[@]}"
expect_batch_purge batch_purge_off ""
run_mem batch_purge_user_delay BWA3_BATCH_PURGE=1 MIMALLOC_PURGE_DELAY=250 -- "${batch_args[@]}"
expect_batch_purge batch_purge_user_delay ""
# An explicit BWA3_BATCH_PURGE that is not applied says so, rather than being dropped silently.
if ! grep -q "BWA3_BATCH_PURGE=1 not applied: an explicit MIMALLOC_PURGE_DELAY" "$PURGE_WORK_DIR/batch_purge_user_delay.log"; then
    echo "FAIL: BWA3_BATCH_PURGE=1 with MIMALLOC_PURGE_DELAY set: no 'not applied' note" >&2
    cat "$PURGE_WORK_DIR/batch_purge_user_delay.log" >&2
    exit 1
fi
# mimalloc reads its options case-insensitively, and the legacy name too: either one
# still turns the per-batch purge off. -1 (never purge) is the value that tells: a
# positive delay already reads back as purging, which turns it off on its own.
run_mem batch_purge_user_lower BWA3_BATCH_PURGE=1 mimalloc_purge_delay=-1 -- "${batch_args[@]}"
expect_batch_purge batch_purge_user_lower ""
run_mem batch_purge_user_reset BWA3_BATCH_PURGE=1 MIMALLOC_RESET_DELAY=-1 -- "${batch_args[@]}"
expect_batch_purge batch_purge_user_reset ""
# The default rule: paired-end reads against this small reference purge every 2nd
# batch on aarch64 Linux only (the reads serve as both mates); single-end reads never.
pe_want=""
if [ "$(uname -s)" = Linux ] && [ "$(uname -m)" = aarch64 ]; then pe_want=2; fi
if ! env -u BWA3_BATCH_PURGE -u BWA3_XBATCH_EXT -u BWA3_XBATCH_SAM "$BWA_MEM3" mem "${batch_args[@]}" "$ref" "$fq" "$fq" \
    > "$PURGE_WORK_DIR/batch_purge_pe_default.sam" 2> "$PURGE_WORK_DIR/batch_purge_pe_default.log"; then
    echo "FAIL: paired-end run with the default purge rule failed" >&2
    cat "$PURGE_WORK_DIR/batch_purge_pe_default.log" >&2
    exit 1
fi
expect_batch_purge batch_purge_pe_default "$pe_want"
for bad in -1 x 2x " 2" "+2"; do
    if env BWA3_BATCH_PURGE="$bad" "$BWA_MEM3" mem "$ref" "$fq" > /dev/null 2> "$PURGE_WORK_DIR/bad.log"; then
        echo "FAIL: BWA3_BATCH_PURGE=$bad was accepted" >&2
        exit 1
    fi
    if ! grep -q "BWA3_BATCH_PURGE must be a non-negative integer" "$PURGE_WORK_DIR/bad.log"; then
        echo "FAIL: BWA3_BATCH_PURGE=$bad: no error message" >&2
        cat "$PURGE_WORK_DIR/bad.log" >&2
        exit 1
    fi
done
echo "ok: SAM byte-identical with BWA3_BATCH_PURGE=1 and 2 over $n_batches batches; 0 and an explicit MIMALLOC_PURGE_DELAY (any case, or MIMALLOC_RESET_DELAY) turn it off; paired-end default purge '${pe_want:-off}' on this host; bad values are rejected"

# --- Check 7: aln has the same default, and its output never depends on it. ---
# run_aln NAME FASTQ WANT_RECORDS [VAR=VALUE ...]: `aln` (single end, one SAM
# record per read) with the given environment, checking the record count.
run_aln() {
    local name="$1" reads="$2" want="$3"
    shift 3
    run_bwa aln "$name" "$reads" "$@" -- -t 2
    if [ "$(grep -vc '^@' "$PURGE_WORK_DIR/$name.sam")" -ne "$want" ]; then
        echo "FAIL: aln ($name) emitted the wrong number of records for $want reads" >&2
        exit 1
    fi
}
run_aln aln_default "$fq" "$n_reads"
expect_delay aln_default -1
expect_warning aln_default no
for env_name in MIMALLOC_PURGE_DELAY MIMALLOC_RESET_DELAY mimalloc_purge_delay; do
    run_aln "aln_${env_name}_override" "$fq" "$n_reads" "$env_name=250"
    expect_delay "aln_${env_name}_override" 250
    expect_warning "aln_${env_name}_override" no
    run_aln "aln_${env_name}_malformed" "$fq" "$n_reads" "$env_name=1s"
    expect_delay "aln_${env_name}_malformed" -1
    expect_warning "aln_${env_name}_malformed" yes
done
if ! "$BWA_MEM3" aln --help > "$PURGE_WORK_DIR/aln_help.log" 2>&1; then
    echo "FAIL: aln --help exited nonzero" >&2
    exit 1
fi
if grep -q 'mimalloc purge delay' "$PURGE_WORK_DIR/aln_help.log"; then
    echo "FAIL: aln --help reached the allocator setup" >&2
    exit 1
fi
# aln reads a fixed 0x40000 reads per batch, with no option to shrink it, so
# reaching a second batch takes one more read than that. Every 100-mer of phix
# with one substitution, its place and base stepped with the read number, keeps
# the reads distinct, so aln's sharing of identical reads cannot shrink the
# per-batch allocations this check is about.
aln_batch_reads=$((0x40000 + 1))
aln_fq="$PURGE_WORK_DIR/aln_batches.fq"
awk -v seq="$seq" -v n="$aln_batch_reads" -v L="$L" -v q="$q" 'BEGIN {
    m = length(seq) - L + 1
    split("A C G T", b, " ")
    for (i = 0; i < n; i++) {
        off = i % m
        k = int(i / m)
        s = substr(seq, off + 1, L)
        p = (k * 7) % L + 1
        c = substr(s, p, 1)
        j = (k % 3) + 1
        for (x = 1; x <= 4 && j > 0; x++) if (b[x] != c && --j == 0) c = b[x]
        printf "@aln%d\n%s%s%s\n+\n%s\n", i, substr(s, 1, p - 1), c, substr(s, p + 1), q
    }
}' > "$aln_fq"
run_aln aln_batched_never "$aln_fq" "$aln_batch_reads"
expect_delay aln_batched_never -1
run_aln aln_batched_purge_now "$aln_fq" "$aln_batch_reads" MIMALLOC_PURGE_DELAY=0
expect_delay aln_batched_purge_now 0
aln_batches="$(grep -c '^\[M::aln\] [0-9]* sequences have been processed' "$PURGE_WORK_DIR/aln_batched_never.log" || true)"
if [ "$aln_batches" -lt 2 ]; then
    echo "FAIL: $aln_batch_reads reads gave $aln_batches aln batch(es); the identity check needs several" >&2
    cat "$PURGE_WORK_DIR/aln_batched_never.log" >&2
    exit 1
fi
if ! diff -q "$PURGE_WORK_DIR/aln_batched_never.sam" "$PURGE_WORK_DIR/aln_batched_purge_now.sam" > /dev/null; then
    echo "FAIL: aln SAM differs between purge delay -1 and 0:" >&2
    diff -u "$PURGE_WORK_DIR/aln_batched_never.sam" "$PURGE_WORK_DIR/aln_batched_purge_now.sam" | head -40 >&2 || true
    exit 1
fi
echo "ok: aln defaults to -1, env overrides and warnings as mem, --help skips setup, SAM byte-identical between purge delay -1 and 0 over $aln_batches batches"

echo "PASS: mem and aln default mimalloc purge delay to -1, env overrides it, unparseable values warn, and output is byte-identical with and without purging (mem: $n_reads reads over $n_batches batches; aln: $aln_batch_reads reads over $aln_batches batches; phix)"
