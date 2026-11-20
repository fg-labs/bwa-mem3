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
# not instrumented. The manifest is executed as shell: use only your own.
#
# Environment:
#   BWA_MEM3_INSTR   instrumented binary (default: ./bwa-mem3.pgo-instr)
#   PGO_TIERS        x86 tiers to train, forced with BWAMEM3_FORCE_TIER
#                    (default: "avx512bw avx2"; a tier the host lacks is
#                    skipped with a warning)
#   PGO_WORK         scratch directory, exported to the manifest as PGO_WORK
#                    (default: a mktemp -d directory, removed when training
#                    succeeds and kept, with its per-run logs, on a failure);
#                    a directory given here is never removed
#   LLVM_PROFDATA    llvm-profdata to merge with (default: the one next to
#                    $CXX, then llvm-profdata-<clang major>, then llvm-profdata)
#   CXX              the clang that built the instrumented binary (default:
#                    clang++), used to find llvm-profdata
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

cxx=${CXX:-clang++}
pd=${LLVM_PROFDATA:-}
if [[ -z $pd ]]; then
    for c in "$($cxx -print-prog-name=llvm-profdata 2> /dev/null || true)" \
        "llvm-profdata-$($cxx -dumpversion 2> /dev/null | cut -d. -f1)" llvm-profdata; do
        if [[ -n $c ]] && command -v "$c" > /dev/null 2>&1; then
            pd=$c
            break
        fi
    done
fi
[[ -n $pd ]] || die "no llvm-profdata found; set LLVM_PROFDATA"

if [[ -n ${PGO_WORK:-} ]]; then
    work=$PGO_WORK
else
    work=$(mktemp -d -t bwa-mem3-pgo-XXXXXX)
    # Raw profiles, logs and the manifest's index builds: removed on success,
    # kept on a failure so its logs can be read.
    trap 'rc=$?; if ((rc == 0)); then rm -rf "$work"; else printf "pgo-train: work dir kept: %s\n" "$work" >&2; fi' EXIT
fi
printf 'pgo-train: work dir %s\n' "$work" >&2
mkdir -p "$work/raw" "$work/logs"
export PGO_WORK=$work
rm -f "$work"/raw/*.profraw
# Runs outside the manifest (version probes) must not add counts to the profile:
# an instrumented binary writes default.profraw to its cwd unless told otherwise.
export LLVM_PROFILE_FILE="$work/discard/%p.profraw"

if [[ $arch == x86_64 ]]; then
    tiers=()
    for t in ${PGO_TIERS:-avx512bw avx2}; do
        # Captured first: grep -q exiting at the match would SIGPIPE the binary
        # under pipefail if it were still writing.
        banner=$(BWAMEM3_FORCE_TIER=$t "$bin" version 2>&1 < /dev/null || true)
        if grep -q "^SIMD runtime: $t " <<< "$banner"; then
            tiers+=("$t")
        else
            printf 'pgo-train: WARNING: this host cannot run tier %s; not trained\n' "$t" >&2
        fi
    done
    [[ ${#tiers[@]} -gt 0 ]] || die "no requested tier runs on this host"
else
    tiers=(native)
fi

n=0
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
        n=$((n + 1))
        log="$work/logs/$tier.$lineno.err"
        printf 'pgo-train: [%s] line %d: bwa-mem3 %s\n' "$tier" "$lineno" "$line" >&2
        start=$SECONDS
        # shellcheck disable=SC2294 # the manifest is shell words by design
        if ! (cd "$work" && eval "LLVM_PROFILE_FILE='$work/raw/%m-%p.profraw' '$bin' $line" > /dev/null 2> "$log"); then
            tail -n 20 "$log" >&2
            die "manifest line $lineno failed (tier $tier): $line"
        fi
        printf 'pgo-train: [%s] line %d done in %d s\n' "$tier" "$lineno" $((SECONDS - start)) >&2
    done < "$manifest"
done
unset BWAMEM3_FORCE_TIER
compgen -G "$work/raw/*.profraw" > /dev/null || die "no .profraw written: is $bin instrumented (make pgo-generate)?"

mkdir -p "$(dirname "$out")"
"$pd" merge -o "$out" "$work"/raw/*.profraw
sha() { { sha256sum "$1" 2> /dev/null || shasum -a 256 "$1"; } | cut -c1-64; }
src=$(git -C "$ROOT" rev-parse HEAD 2> /dev/null || echo unknown)
dirty=$(git -C "$ROOT" status --porcelain --untracked-files=no 2> /dev/null | grep -v -e ' pgo/' | head -1 || true)
{
    printf 'source_commit=%s%s\n' "$src" "${dirty:+ (worktree modified)}"
    printf 'binary=%s\n' "$("$bin" version 2> /dev/null | head -1)"
    printf 'compiler=%s\n' "$("$bin" version 2> /dev/null | sed -n 's/^Compiler: //p')"
    printf 'llvm_profdata=%s\n' "$("$pd" --version 2> /dev/null | grep -i -m1 'version' | sed 's/^ *//')"
    printf 'arch=%s\n' "$arch"
    printf 'tiers=%s\n' "${tiers[*]}"
    printf 'runs=%d\n' "$n"
    printf 'manifest_sha256=%s\n' "$(sha "$manifest")"
    printf 'profile_sha256=%s\n' "$(sha "$out")"
} > "${out%.profdata}.meta"
printf 'pgo-train: wrote %s (%d runs over %d tier(s)) and %s\n' "$out" "$n" "${#tiers[@]}" "${out%.profdata}.meta" >&2
cat "${out%.profdata}.meta" >&2
