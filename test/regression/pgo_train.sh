#!/usr/bin/env bash
# test/regression/pgo_train.sh
#
# Regression: scripts/pgo-train.sh (what trains the committed
# pgo/<arch>.profdata), scripts/find-llvm-profdata.sh (its llvm-profdata
# lookup) and the committed profiles' .meta files. Runs on any host, with
# stubs: `uname -m` answers x86_64; the instrumented binary reports the forced
# tier and `Compiler: clang 19.1.7`, writes one raw profile per run and refuses
# an index whose outputs exist, as `index` does; llvm-profdata records its
# arguments. Checked:
#   - the committed pgo/train.manifest runs at two x86 tiers in one work
#     directory: the second tier's runs, its index builds included, succeed,
#     with a space in every data path and in the work directory (the stub
#     binary fails on an absolute argument that does not exist, so a path
#     split in two fails the run);
#   - a relative PGO_WORK is used by absolute path (the runs change into it);
#   - an apostrophe in PGO_WORK and in the binary's path trains (paths never
#     enter the shell source the run lines are evaluated as);
#   - a PGO_WORK another training holds (its .pgo-train.lock exists) fails
#     before any run, leaving that lock and its raw profiles alone;
#   - an output another training holds (its .lock directory exists) fails
#     before the merge, leaving the output, the lock and any .meta as they were;
#     a successful training leaves no .tmp and no lock behind;
#   - the merge gets each run line's raw profile at each tier exactly once: an
#     `@N` line's as `--weighted-input=N,<its profile>`, every other line's as
#     a bare path (counts derived from the manifest);
#   - with neither CXX nor LLVM_PROFDATA set, the llvm-profdata is the one for
#     the clang major the binary reports (via clang++-19), not the one next to
#     a different clang++ on PATH;
#   - the .meta names the binary's version line, and a binary whose version
#     differs from scripts/version.sh for the checkout draws a warning;
#   - a weight with a leading zero (`@010`, `@08`) or `@0` fails naming the
#     line, so the log and the merge cannot read it differently;
#   - a tier the binary cannot run fails the training, naming the tier;
#   - a failed merge leaves an existing output profile as it was, with no
#     .tmp file left;
#   - find-llvm-profdata.sh: LLVM_PROFDATA wins, an unversioned
#     llvm-profdata of another LLVM major is refused, and one of another major
#     that CXX -print-prog-name answers is skipped for llvm-profdata-MAJOR;
#   - every committed pgo/<arch>.profdata has a pgo/<arch>.meta whose
#     profile_sha256 is the file's sha256 and whose arch= is <arch>; a
#     manifest_sha256 that differs from pgo/train.manifest is a WARN, not a
#     failure (a comment-only manifest edit need not retrain).
#
# Inputs: none (stubs only; no compiler, profile tool or data needed).

set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."
root=$PWD

stub_dir="$(mktemp -d -t bwamem3-pgo-train-XXXXXX)"
trap 'rm -rf "$stub_dir"' EXIT
out_file="$stub_dir/out"
err_file="$stub_dir/err"
fail=0

sha256() { { sha256sum "$1" 2> /dev/null || shasum -a 256 "$1"; } | cut -c1-64; }

bin_dir="$stub_dir/bin"
mkdir -p "$bin_dir" "$stub_dir/llvm21"
real_uname=$(command -v uname)
cat > "$bin_dir/uname" << EOF
#!/bin/sh
if [ "\$1" = -m ]; then echo x86_64; else exec '$real_uname' "\$@"; fi
EOF
# The instrumented binary. NO_TIER makes it run no tier but avx2 (a host
# without AVX-512BW).
cat > "$bin_dir/bwa-mem3.pgo-instr" << 'EOF'
#!/bin/sh
if [ "$1" = version ]; then
    echo "bwa-mem3 stub"
    echo "Compiler: clang 19.1.7"
    if [ -n "$NO_TIER" ]; then echo "SIMD runtime: avx2 (stub)"; else echo "SIMD runtime: ${BWAMEM3_FORCE_TIER:-avx2} (stub)"; fi
    exit 0
fi
f=$(printf '%s' "$LLVM_PROFILE_FILE" | sed -e 's/%m/0/' -e "s/%p/$$/")
mkdir -p "$(dirname "$f")" && : > "$f"
# Every absolute argument must exist: a data path split at a space does not.
for a in "$@"; do
    case "$a" in
        /*) [ -e "$a" ] || { echo "no such file: $a" >&2; exit 1; } ;;
    esac
done
if [ "$1" = index ]; then
    for s in amb ann pac 0123 bwt.2bit.64; do
        if [ -e "$2.$s" ]; then
            echo "ERROR: output exists: $2.$s; use --force to replace known index artifacts" >&2
            exit 1
        fi
    done
    for s in amb ann pac 0123 bwt.2bit.64; do : > "$2.$s"; done
fi
EOF
# The clang 19 llvm-profdata (recording: a line per call in merge-args, and the
# last call's arguments one per line in merge-argv, as the paths hold spaces;
# MERGE_FAIL makes it fail after writing a partial output), reached through
# clang++-19.
cat > "$bin_dir/llvm-profdata-19" << EOF
#!/bin/sh
if [ "\$1" = --version ]; then echo "LLVM version 19.1.7"; exit 0; fi
echo "\$*" >> "$stub_dir/merge-args"
printf '%s\n' "\$@" > "$stub_dir/merge-argv"
while [ \$# -gt 0 ]; do
    if [ "\$1" = -o ]; then echo partial > "\$2"; [ -z "\$MERGE_FAIL" ] || exit 1; exit 0; fi
    shift
done
exit 1
EOF
cat > "$bin_dir/clang++-19" << EOF
#!/bin/sh
case "\$1" in
    -print-prog-name=llvm-profdata) echo "$bin_dir/llvm-profdata-19" ;;
    -dumpversion) echo 19.1.7 ;;
    *) exit 1 ;;
esac
EOF
# A different clang on PATH, with its own llvm-profdata next to it: neither may
# be picked for the clang 19 binary.
cat > "$bin_dir/clang++" << EOF
#!/bin/sh
case "\$1" in
    -print-prog-name=llvm-profdata) echo "$stub_dir/llvm21/llvm-profdata" ;;
    -dumpversion) echo 21.1.0 ;;
    *) exit 1 ;;
esac
EOF
for decoy in "$stub_dir/llvm21/llvm-profdata" "$bin_dir/llvm-profdata"; do
    cat > "$decoy" << EOF
#!/bin/sh
if [ "\$1" = --version ]; then echo "LLVM version 21.1.0"; exit 0; fi
echo "\$0 \$*" >> "$stub_dir/wrong-profdata"
exit 1
EOF
done
chmod +x "$bin_dir/"* "$stub_dir/llvm21/llvm-profdata"
: > "$stub_dir/da ta"

train_env=(PATH="$bin_dir:$PATH" BWA_MEM3_INSTR="$bin_dir/bwa-mem3.pgo-instr" PGO_TIERS="avx512bw avx2")
# The manifest's ${VAR} data paths (THREADS, written with a default, is left
# out), each with a space in it.
for v in $(grep -oE '[{][A-Z0-9_]+[}]' pgo/train.manifest | tr -d '{}' | sort -u); do
    [[ $v == PGO_WORK ]] || train_env+=("$v=$stub_dir/da ta")
done

# train <work dir> <out profile> <manifest> [VAR=value...]: run pgo-train.sh
# with CXX and LLVM_PROFDATA unset; sets rc.
train() {
    local work=$1 out=$2 manifest=$3
    shift 3
    rc=0
    env -u CXX -u LLVM_PROFDATA "${train_env[@]}" PGO_WORK="$work" "$@" \
        bash scripts/pgo-train.sh -o "$out" "$manifest" > "$out_file" 2> "$err_file" || rc=$?
}

# 1. The committed manifest, both tiers, with a space in every data path and in
# the work directory.
work="$stub_dir/wo rk"
train "$work" "$stub_dir/prof/x86_64.profdata" pgo/train.manifest
if ((rc != 0)) || ! grep -qx 'tiers=avx512bw avx2' "$stub_dir/prof/x86_64.meta" 2> /dev/null; then
    echo "FAIL: pgo-train.sh over pgo/train.manifest at two x86 tiers, paths with a space: expected success training both (exit $rc)" >&2
    tail -n 20 "$err_file" >&2
    fail=1
elif ! grep -qx "profile_sha256=$(sha256 "$stub_dir/prof/x86_64.profdata")" "$stub_dir/prof/x86_64.meta" \
    || compgen -G "$stub_dir/prof/*.tmp" > /dev/null || [[ -e $stub_dir/prof/x86_64.profdata.lock ]]; then
    echo "FAIL: pgo-train.sh: expected a .meta naming the written profile's sha256, and no .tmp or lock left" >&2
    ls -la "$stub_dir/prof" >&2
    fail=1
else
    echo "ok: pgo-train.sh runs pgo/train.manifest at two x86 tiers, with a space in the data and work paths"
fi

# 2. What reached the merge: one llvm-profdata-19 call naming each run line's
# raw profile at each tier exactly once, weighted as its line says.
if [[ -e $stub_dir/wrong-profdata ]]; then
    echo "FAIL: pgo-train.sh merged with an llvm-profdata of another clang: $(cat "$stub_dir/wrong-profdata")" >&2
    fail=1
elif [[ "$(grep -c . "$stub_dir/merge-args" 2> /dev/null || true)" != 1 ]]; then
    echo "FAIL: pgo-train.sh: expected one merge by the clang 19 llvm-profdata (found through clang++-19), got: $(cat "$stub_dir/merge-args" 2> /dev/null)" >&2
    fail=1
else
    echo "ok: pgo-train.sh picks the llvm-profdata of the binary's clang major, not the clang++ on PATH"
    args=()
    while IFS= read -r a; do args+=("$a"); done < "$stub_dir/merge-argv"
    inputs=("${args[@]:3}")
    bad=0
    runs=0
    lineno=0
    while IFS= read -r line || [[ -n $line ]]; do
        lineno=$((lineno + 1))
        [[ $line =~ ^[[:space:]]*(#|$) || $line == '!'* ]] && continue
        runs=$((runs + 1))
        w=1
        [[ $line =~ ^[[:space:]]*@([0-9]+)[[:space:]] ]] && w=${BASH_REMATCH[1]}
        for t in avx512bw avx2; do
            # The stub names its raw profiles <tier>.<line>.0-<pid>.profraw.
            raw="$work/raw/$t.$lineno.0-"
            if ((w == 1)); then
                form="^${raw}[0-9]*\.profraw\$"
            else
                form="^--weighted-input=$w,${raw}[0-9]*\.profraw\$"
            fi
            n=$(printf '%s\n' "${inputs[@]}" | grep -cF -- "$raw" || true)
            n_form=$(printf '%s\n' "${inputs[@]}" | grep -c -- "$form" || true)
            if [[ $n != 1 || $n_form != 1 ]]; then
                echo "FAIL: pgo-train.sh merge: manifest line $lineno, tier $t (weight $w): expected one input matching $form, found $n ($n_form in that form)" >&2
                bad=1
            fi
        done
    done < pgo/train.manifest
    if ((${#inputs[@]} != 2 * runs)); then
        echo "FAIL: pgo-train.sh merge: expected $((2 * runs)) inputs ($runs run lines x 2 tiers), got ${#inputs[@]}" >&2
        bad=1
    fi
    if ((bad)); then
        fail=1
    else
        echo "ok: pgo-train.sh merges every run line's profile at both tiers ($((2 * runs)) inputs), @N lines weighted N"
    fi
fi

# 3. Provenance: the .meta records the binary's version line, and a binary
# whose version is not the checkout's draws a warning.
if ! grep -qx 'binary=bwa-mem3 stub' "$stub_dir/prof/x86_64.meta" 2> /dev/null \
    || ! grep -qx 'compiler=clang 19.1.7' "$stub_dir/prof/x86_64.meta" 2> /dev/null \
    || ! grep -qF 'warning: ' "$err_file" || ! grep -qF 'reports version bwa-mem3 stub' "$err_file"; then
    echo "FAIL: pgo-train.sh: expected binary= and compiler= from the binary in the .meta, and a warning that its version is not the checkout's" >&2
    fail=1
else
    echo "ok: pgo-train.sh records the binary's version and warns when it is not the checkout's"
fi

# 4. Weights: decimal only.
for w in 010 08 0; do
    printf '@%s mem x\n' "$w" > "$stub_dir/weight.manifest"
    train "$stub_dir/work-w$w" "$stub_dir/w/x86_64.profdata" "$stub_dir/weight.manifest"
    if ((rc == 0)) || ! grep -qF "manifest line 1: weight must be a positive integer" "$err_file"; then
        echo "FAIL: pgo-train.sh: @$w: expected a failure naming manifest line 1's weight (exit $rc)" >&2
        tail -n 5 "$err_file" >&2
        fail=1
    else
        echo "ok: pgo-train.sh refuses the weight @$w"
    fi
done

# 5. A tier the binary cannot run fails the training, naming it.
printf 'mem x\n' > "$stub_dir/one.manifest"
train "$stub_dir/work-tier" "$stub_dir/t/x86_64.profdata" "$stub_dir/one.manifest" NO_TIER=1
if ((rc == 0)) || ! grep -qF "cannot run tier avx512bw" "$err_file" || [[ -e $stub_dir/t/x86_64.profdata ]]; then
    echo "FAIL: pgo-train.sh: a host without avx512bw: expected a failure naming avx512bw and no profile (exit $rc)" >&2
    tail -n 5 "$err_file" >&2
    fail=1
else
    echo "ok: pgo-train.sh fails on a tier the host cannot run"
fi

# 6. A failed merge keeps the existing profile and leaves no .tmp.
mkdir -p "$stub_dir/keep"
echo previous > "$stub_dir/keep/x86_64.profdata"
train "$stub_dir/work-merge" "$stub_dir/keep/x86_64.profdata" "$stub_dir/one.manifest" MERGE_FAIL=1
if ((rc == 0)) || [[ "$(cat "$stub_dir/keep/x86_64.profdata")" != previous ]] \
    || [[ -e $stub_dir/keep/x86_64.profdata.tmp ]] || ! grep -qF "merge failed" "$err_file"; then
    echo "FAIL: pgo-train.sh: a failed merge: expected a failure with the old profile kept and no .tmp (exit $rc)" >&2
    fail=1
else
    echo "ok: pgo-train.sh keeps the old profile when the merge fails"
fi

# 6b. A relative PGO_WORK: the runs change into it, so it is used by absolute
# path (relative, their logs would land under it twice, and fail).
rc=0
(cd "$stub_dir" && env -u CXX -u LLVM_PROFDATA "${train_env[@]}" PGO_WORK=relwork \
    bash "$root/scripts/pgo-train.sh" -o "$stub_dir/rel/x86_64.profdata" "$stub_dir/one.manifest") \
    > "$out_file" 2> "$err_file" || rc=$?
if ((rc != 0)) || [[ ! -s $stub_dir/rel/x86_64.meta ]] || ! compgen -G "$stub_dir/relwork/logs/*" > /dev/null; then
    echo "FAIL: pgo-train.sh with PGO_WORK=relwork: expected success with its logs in relwork/logs (exit $rc)" >&2
    tail -n 5 "$err_file" >&2
    fail=1
else
    echo "ok: pgo-train.sh uses a relative PGO_WORK by absolute path"
fi

# 6c. An output another training holds: refused before the merge, with the
# output, its .meta and the other run's lock left alone.
mkdir -p "$stub_dir/locked/x86_64.profdata.lock"
echo previous > "$stub_dir/locked/x86_64.profdata"
echo previous > "$stub_dir/locked/x86_64.meta"
: > "$stub_dir/merge-args"
train "$stub_dir/work-lock" "$stub_dir/locked/x86_64.profdata" "$stub_dir/one.manifest"
if ((rc == 0)) || ! grep -qF "another pgo-train.sh is writing" "$err_file" \
    || [[ "$(cat "$stub_dir/locked/x86_64.profdata")" != previous || "$(cat "$stub_dir/locked/x86_64.meta")" != previous ]] \
    || [[ ! -d $stub_dir/locked/x86_64.profdata.lock || -s $stub_dir/merge-args ]]; then
    echo "FAIL: pgo-train.sh on a locked output: expected a refusal before the merge with everything kept (exit $rc)" >&2
    tail -n 5 "$err_file" >&2
    fail=1
else
    echo "ok: pgo-train.sh refuses an output another training holds"
fi

# 6d. An apostrophe in the work directory and in the binary's path.
quoted_bin="$stub_dir/it's bin/bwa-mem3.pgo-instr"
mkdir -p "${quoted_bin%/*}"
cp "$bin_dir/bwa-mem3.pgo-instr" "$quoted_bin"
train "$stub_dir/it's work" "$stub_dir/quoted/x86_64.profdata" "$stub_dir/one.manifest" BWA_MEM3_INSTR="$quoted_bin"
if ((rc != 0)) || [[ ! -s $stub_dir/quoted/x86_64.meta ]]; then
    echo "FAIL: pgo-train.sh with an apostrophe in PGO_WORK and BWA_MEM3_INSTR: expected success (exit $rc)" >&2
    tail -n 5 "$err_file" >&2
    fail=1
else
    echo "ok: pgo-train.sh trains with an apostrophe in PGO_WORK and in the binary's path"
fi

# 6e. A work directory another training holds: refused before any run, with
# its lock and raw profiles left alone.
mkdir -p "$stub_dir/work-busy/.pgo-train.lock" "$stub_dir/work-busy/raw"
echo other > "$stub_dir/work-busy/raw/other.1.0-1.profraw"
: > "$stub_dir/merge-args"
train "$stub_dir/work-busy" "$stub_dir/busy/x86_64.profdata" "$stub_dir/one.manifest"
if ((rc == 0)) || ! grep -qF "another pgo-train.sh is using PGO_WORK" "$err_file" \
    || [[ ! -d $stub_dir/work-busy/.pgo-train.lock || ! -s $stub_dir/work-busy/raw/other.1.0-1.profraw ]] \
    || [[ -s $stub_dir/merge-args || -e $stub_dir/busy/x86_64.profdata ]]; then
    echo "FAIL: pgo-train.sh on a PGO_WORK another training holds: expected a refusal before any run with its lock and raw profiles kept (exit $rc)" >&2
    tail -n 5 "$err_file" >&2
    fail=1
else
    echo "ok: pgo-train.sh refuses a PGO_WORK another training holds"
fi
if [[ -e $stub_dir/work-lock/.pgo-train.lock || -e "$stub_dir/it's work/.pgo-train.lock" ]]; then
    echo "FAIL: pgo-train.sh left its PGO_WORK lock behind" >&2
    fail=1
fi

# 7. find-llvm-profdata.sh on its own.
rc=0
got=$(LLVM_PROFDATA=/x/llvm-profdata PATH="$bin_dir:$PATH" bash scripts/find-llvm-profdata.sh clang++ 2> "$err_file") || rc=$?
if ((rc != 0)) || [[ $got != /x/llvm-profdata ]]; then
    echo "FAIL: find-llvm-profdata.sh: LLVM_PROFDATA must win, got '$got' (exit $rc)" >&2
    fail=1
else
    echo "ok: find-llvm-profdata.sh: LLVM_PROFDATA wins"
fi
# Only an unversioned LLVM 21 llvm-profdata for clang 18: refused. The PATH is
# the stub plus the tools the script runs, so a host clang++-18 or
# llvm-profdata-18 (Ubuntu runners ship one) cannot satisfy the lookup.
only_dir="$stub_dir/only-unversioned"
mkdir -p "$only_dir"
ln -s "$bin_dir/llvm-profdata" "$only_dir/llvm-profdata"
for tool in bash sed head; do
    ln -s "$(command -v "$tool")" "$only_dir/$tool"
done
rc=0
got=$(env -u LLVM_PROFDATA PATH="$only_dir" bash scripts/find-llvm-profdata.sh '' 18 2> "$err_file") || rc=$?
if ((rc == 0)) || ! grep -qF "is LLVM 21, not 18; set LLVM_PROFDATA" "$err_file"; then
    echo "FAIL: find-llvm-profdata.sh: an LLVM 21 llvm-profdata for clang 18 must be refused, got '$got' (exit $rc)" >&2
    fail=1
else
    echo "ok: find-llvm-profdata.sh refuses an llvm-profdata of another LLVM major"
fi
# A clang 19 whose -print-prog-name answers an LLVM 21 llvm-profdata (one it
# found on PATH): skipped, and the search goes on to clang++-19's.
cat > "$bin_dir/clang19-path21" << EOF
#!/bin/sh
case "\$1" in
    -print-prog-name=llvm-profdata) echo "$stub_dir/llvm21/llvm-profdata" ;;
    -dumpversion) echo 19.1.7 ;;
    *) exit 1 ;;
esac
EOF
chmod +x "$bin_dir/clang19-path21"
rc=0
got=$(env -u LLVM_PROFDATA PATH="$bin_dir:$PATH" bash scripts/find-llvm-profdata.sh "$bin_dir/clang19-path21" 2> "$err_file") || rc=$?
if ((rc != 0)) || [[ $got != "$bin_dir/llvm-profdata-19" ]]; then
    echo "FAIL: find-llvm-profdata.sh: a clang 19 naming an LLVM 21 llvm-profdata: expected $bin_dir/llvm-profdata-19, got '$got' (exit $rc)" >&2
    cat "$err_file" >&2
    fail=1
else
    echo "ok: find-llvm-profdata.sh skips a named llvm-profdata of another LLVM major"
fi

# 8. The committed profiles' provenance.
n_profiles=0
for p in pgo/*.profdata; do
    [[ -e $p ]] || continue
    n_profiles=$((n_profiles + 1))
    arch=$(basename "$p" .profdata)
    meta="pgo/$arch.meta"
    if [[ ! -r $meta ]]; then
        echo "FAIL: $p has no $meta" >&2
        fail=1
        continue
    fi
    want=$(sha256 "$p")
    if ! grep -qx "profile_sha256=$want" "$meta" || ! grep -qx "arch=$arch" "$meta"; then
        echo "FAIL: $meta does not describe $p: expected profile_sha256=$want and arch=$arch" >&2
        fail=1
    else
        echo "ok: $meta matches $p"
    fi
    if ! grep -qx "manifest_sha256=$(sha256 pgo/train.manifest)" "$meta"; then
        echo "WARN: $meta was trained on another pgo/train.manifest (fine for a comment-only edit; retrain otherwise)"
    fi
done
if ((n_profiles == 0)); then
    echo "SKIP: no committed pgo/*.profdata to check against its .meta"
fi

if ((fail)); then
    echo "FAIL: pgo_train (see the FAIL lines above)" >&2
    exit 1
fi
echo "PASS: pgo_train (training script, merge inputs and weights, llvm-profdata lookup, .meta provenance)"
