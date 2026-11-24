#!/usr/bin/env bash
# Train a PGO profile for the committed pgo/<arch>.profdata.
#
# Runs every line of a training manifest through the instrumented binary from
# `make pgo-generate` (once per x86 kernel tier, so each tier's kernels get
# counts), merges the raw profiles into one .profdata with llvm-profdata, and
# writes a .meta file next to it naming what it was trained from.
#
# Usage:
#   make pgo-generate CXX=clang++ CC=clang
#   scripts/pgo-train.sh [-o OUT.profdata] MANIFEST
#
# OUT defaults to pgo/<arch>.profdata (arch from `uname -m`: x86_64 or aarch64),
# the file the default build reads (see PGO= in the Makefile). Write it with the
# oldest supported clang (CLANG_MIN in the Makefile): newer clangs read older
# profiles (but may match fewer functions; make pgo-check counts the misses),
# older clangs cannot read newer ones.
#
# Manifest (see pgo/train.manifest): one run per line, `#` comments and blank
# lines ignored. A line is the bwa-mem3 argument list as shell words (so
# ${VARS} from the environment expand and quoting works): its stdout goes to
# /dev/null. A line starting with `!` is a shell command run once per tier
# before the runs that follow it (setup, e.g. copying a FASTA to index); it is
# not instrumented. Every line runs once per tier in the same PGO_WORK, so a
# setup line and the runs after it must leave nothing that makes the next
# tier's pass fail (`index` refuses to replace an existing index, so the
# manifest removes each index it builds). A run line may start with `@N` (a
# positive integer, no leading zeros) to weight that run's counts N times in
# the merge (llvm-profdata --weighted-input). The manifest is executed as
# shell: use only your own.
#
# The .meta file records source_commit, the checkout's HEAD when training runs,
# and binary, the instrumented binary's version line. They name the same source
# only when the binary was built from that HEAD: the script warns when the
# binary's version differs from scripts/version.sh for the checkout (rebuild
# with make pgo-generate).
#
# Environment:
#   BWA_MEM3_INSTR   instrumented binary (default: ./bwa-mem3.pgo-instr)
#   PGO_TIERS        x86 tiers to train, forced with BWAMEM3_FORCE_TIER
#                    (default: "avx512bw avx2"; a tier the host cannot run
#                    fails the training, so a profile never silently lacks
#                    a tier)
#   PGO_WORK         scratch directory, exported to the manifest as PGO_WORK
#                    by absolute path (default: a mktemp -d directory, removed
#                    when training succeeds and kept, with its per-run logs, on
#                    a failure); a directory given here is never removed, and
#                    one training at a time may use it (it holds
#                    PGO_WORK/.pgo-train.lock while it runs)
#   LLVM_PROFDATA    llvm-profdata to merge with (default: what
#                    scripts/find-llvm-profdata.sh finds for $CXX)
#   CXX              the clang that built the instrumented binary, used to find
#                    llvm-profdata (default: none; the clang major the binary's
#                    `Compiler:` line reports picks it, not the clang++ on PATH)
set -euo pipefail

die() {
    printf 'pgo-train: %s\n' "$*" >&2
    exit 1
}

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
arch=$(uname -m)
case $arch in arm64) arch=aarch64 ;; x86_64 | aarch64) ;; *) die "unsupported arch $arch" ;; esac
out="$ROOT/pgo/$arch.profdata"
while getopts "o:h" opt; do
    case $opt in
        o) out=$OPTARG ;;
        h)
            sed -n '2,/^set -euo/p' "${BASH_SOURCE[0]}" | sed -e '$d' -e 's/^# \{0,1\}//'
            exit 0
            ;;
        *) die "usage: $0 [-o OUT.profdata] MANIFEST" ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -eq 1 ]] || die "usage: $0 [-o OUT.profdata] MANIFEST"
manifest=$1
[[ -r $manifest ]] || die "cannot read manifest $manifest"

bin=${BWA_MEM3_INSTR:-./bwa-mem3.pgo-instr}
[[ -x $bin ]] || die "no instrumented binary $bin (run make pgo-generate)"
bin=$(cd "$(dirname "$bin")" && pwd)/$(basename "$bin")

meta="${out%.profdata}.meta"
lock="$out.lock"
lock_held=
auto_work=
work_lock=
# On exit: release the work directory's lock and the output lock (and the
# temporary files written under the latter), and remove a mktemp work directory
# when training succeeded (raw profiles, logs and the manifest's index builds;
# kept on a failure so its logs can be read).
cleanup() {
    local rc=$?
    if [[ -n $lock_held ]]; then
        rm -f "$out.tmp" "$meta.tmp"
        rmdir "$lock" 2> /dev/null || true
    fi
    if [[ -n $work_lock ]]; then rmdir "$work_lock" 2> /dev/null || true; fi
    if [[ -n $auto_work ]]; then
        if ((rc == 0)); then rm -rf "$work"; else printf 'pgo-train: work dir kept: %s\n' "$work" >&2; fi
    fi
}
trap cleanup EXIT
if [[ -n ${PGO_WORK:-} ]]; then
    work=$PGO_WORK
else
    work=$(mktemp -d -t bwa-mem3-pgo-XXXXXX)
    auto_work=1
fi
mkdir -p "$work/raw" "$work/logs"
# Absolute, so the paths built from it still hold inside the runs, which
# change into it.
work=$(cd "$work" && pwd)
printf 'pgo-train: work dir %s\n' "$work" >&2
export PGO_WORK=$work
# Held before the raw profiles are cleared: two trainings sharing a PGO_WORK
# would clear and merge each other's counts.
mkdir "$work/.pgo-train.lock" 2> /dev/null \
    || die "$work/.pgo-train.lock exists: another pgo-train.sh is using PGO_WORK=$work (remove the lock if none is)"
work_lock="$work/.pgo-train.lock"
rm -f "$work"/raw/*.profraw
# Runs outside the manifest (version probes) must not add counts to the profile:
# an instrumented binary writes default.profraw to its cwd unless told otherwise.
export LLVM_PROFILE_FILE="$work/discard/%p.profraw"

# Captured whole: `| head` could SIGPIPE the binary under pipefail.
banner=$("$bin" version 2> /dev/null < /dev/null || true)
bin_version=$(head -n 1 <<< "$banner")
bin_compiler=$(sed -n 's/^Compiler: //p' <<< "$banner" | head -n 1)
src_version=$(bash "$ROOT/scripts/version.sh" 2> /dev/null || echo unknown)
if [[ $bin_version != "$src_version" ]]; then
    printf 'pgo-train: warning: %s reports version %s, but this checkout is %s: the .meta source_commit names the checkout, not the source the binary was built from (rebuild with make pgo-generate)\n' \
        "$bin" "${bin_version:-<none>}" "$src_version" >&2
fi

pd=${LLVM_PROFDATA:-}
if [[ -z $pd ]]; then
    # Without CXX the clang major comes from the binary itself, so a different
    # clang++ on PATH cannot pick an llvm-profdata of the wrong version.
    major=
    if [[ -z ${CXX:-} ]]; then
        [[ $bin_compiler =~ ^clang\ ([0-9]+)\. ]] \
            || die "$bin reports 'Compiler: ${bin_compiler:-<none>}', not LLVM clang; set CXX or LLVM_PROFDATA"
        major=${BASH_REMATCH[1]}
    fi
    pd=$(bash "$ROOT/scripts/find-llvm-profdata.sh" "${CXX:-}" "$major") || die "no llvm-profdata found; set LLVM_PROFDATA"
fi

if [[ $arch == x86_64 ]]; then
    tiers=()
    for t in ${PGO_TIERS:-avx512bw avx2}; do
        # Captured first: grep -q exiting at the match would SIGPIPE the binary
        # under pipefail if it were still writing.
        banner=$(BWAMEM3_FORCE_TIER=$t "$bin" version 2>&1 < /dev/null || true)
        if grep -q "^SIMD runtime: $t " <<< "$banner"; then
            tiers+=("$t")
        else
            # A tier left out would ship compiled as cold code: train it on a
            # host that runs it, or name fewer tiers in PGO_TIERS on purpose.
            die "this host cannot run tier $t (set PGO_TIERS to train only the tiers it runs)"
        fi
    done
    [[ ${#tiers[@]} -gt 0 ]] || die "PGO_TIERS names no tier"
else
    tiers=(native)
fi

n=0
weight=()
for tier in "${tiers[@]}"; do
    if [[ $tier == native ]]; then unset BWAMEM3_FORCE_TIER; else export BWAMEM3_FORCE_TIER=$tier; fi
    lineno=0
    while IFS= read -r line || [[ -n $line ]]; do
        lineno=$((lineno + 1))
        [[ $line =~ ^[[:space:]]*(#|$) ]] && continue
        if [[ $line == '!'* ]]; then
            # stdin is /dev/null so a command that reads it cannot eat the
            # rest of the manifest, which the loop reads on stdin.
            (cd "$work" && eval "${line:1}") < /dev/null || die "manifest line $lineno (setup) failed: $line"
            continue
        fi
        w=1
        if [[ $line =~ ^[[:space:]]*@([0-9]+)[[:space:]]+(.*)$ ]]; then
            w=${BASH_REMATCH[1]}
            line=${BASH_REMATCH[2]}
            # Decimal only: bash arithmetic would read a leading zero as octal,
            # while llvm-profdata reads the same string as decimal.
            [[ $w =~ ^[1-9][0-9]*$ ]] || die "manifest line $lineno: weight must be a positive integer without leading zeros (got @$w)"
        fi
        weight[lineno]=$w
        n=$((n + 1))
        log="$work/logs/$tier.$lineno.err"
        printf 'pgo-train: [%s] line %d (weight %s): bwa-mem3 %s\n' "$tier" "$lineno" "$w" "$line" >&2
        start=$SECONDS
        # Only the manifest text is shell source: the paths stay in variables,
        # so a quote in one cannot break the line.
        # shellcheck disable=SC2294 # the manifest is shell words by design
        if ! (cd "$work" && export LLVM_PROFILE_FILE="$work/raw/$tier.$lineno.%m-%p.profraw" \
            && eval '"$bin"' "$line" > /dev/null 2> "$log" < /dev/null); then
            tail -n 20 "$log" >&2
            die "manifest line $lineno failed (tier $tier): $line"
        fi
        compgen -G "$work/raw/$tier.$lineno.*.profraw" > /dev/null \
            || die "manifest line $lineno (tier $tier) wrote no raw profile: is $bin instrumented (make pgo-generate)?"
        printf 'pgo-train: [%s] line %d done in %d s\n' "$tier" "$lineno" $((SECONDS - start)) >&2
    done < "$manifest"
done
unset BWAMEM3_FORCE_TIER
compgen -G "$work/raw/*.profraw" > /dev/null || die "the manifest has no run line"

mkdir -p "$(dirname "$out")"
# One writer at a time per output: the profile and its .meta are published
# together under the lock, so two trainings of the same output cannot pair one
# run's profile with the other's .meta.
mkdir "$lock" 2> /dev/null || die "$lock exists: another pgo-train.sh is writing $out (remove $lock if none is)"
lock_held=1
# Raw profiles are named <tier>.<manifest line>.<module hash>-<pid>.profraw, so
# each one takes its line's weight.
inputs=()
for f in "$work"/raw/*.profraw; do
    lineno=$(basename "$f" | cut -d. -f2)
    w=${weight[lineno]:-1}
    if [[ $w == 1 ]]; then inputs+=("$f"); else inputs+=("--weighted-input=$w,$f"); fi
done
# Merged to a temporary file first, so a failed merge leaves the committed
# profile as it was. Its .meta is written from that file, then the two are
# moved into place one after the other, so the profile_sha256 it records is
# the merged profile's whatever else touches the output path. A training killed
# between the two moves leaves the new profile beside the old .meta; the
# profile_sha256 check (test/regression/pgo_train.sh) reports that pair, and
# training again replaces both.
"$pd" merge -o "$out.tmp" "${inputs[@]}" || die "llvm-profdata merge failed"
[[ -s $out.tmp ]] || die "llvm-profdata merge wrote no profile"
sha() { { sha256sum "$1" 2> /dev/null || shasum -a 256 "$1"; } | cut -c1-64; }
src=$(git -C "$ROOT" rev-parse HEAD 2> /dev/null || echo unknown)
dirty=$(git -C "$ROOT" status --porcelain --untracked-files=no 2> /dev/null | grep -v -e ' pgo/' | head -1 || true)
{
    printf 'source_commit=%s%s\n' "$src" "${dirty:+ (worktree modified)}"
    printf 'binary=%s\n' "$bin_version"
    printf 'compiler=%s\n' "$bin_compiler"
    printf 'llvm_profdata=%s\n' "$("$pd" --version 2> /dev/null | grep -i -m1 'version' | sed 's/^ *//')"
    printf 'arch=%s\n' "$arch"
    printf 'tiers=%s\n' "${tiers[*]}"
    printf 'runs=%d\n' "$n"
    printf 'manifest_sha256=%s\n' "$(sha "$manifest")"
    printf 'profile_sha256=%s\n' "$(sha "$out.tmp")"
} > "$meta.tmp"
mv -f "$out.tmp" "$out"
mv -f "$meta.tmp" "$meta"
printf 'pgo-train: wrote %s (%d runs over %d tier(s)) and %s\n' "$out" "$n" "${#tiers[@]}" "$meta" >&2
cat "$meta" >&2
