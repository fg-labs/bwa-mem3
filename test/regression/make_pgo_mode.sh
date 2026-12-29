#!/usr/bin/env bash
# test/regression/make_pgo_mode.sh
#
# Regression: how the Makefile resolves PGO= into the mode the build uses
# (BWA_PGO_MODE), read back with `make -s print-BWA_PGO_MODE`, and the flags it
# adds. Checked:
#   - PGO= validation: an unknown value and a multi-word value fail; an invalid
#     value inherited from the environment is ignored with a warning.
#   - PGO=off, a gcc toolchain, ASAN=1, and EXTRA_CXXFLAGS with its own
#     -fprofile-use resolve auto to off without a NOTE; PGO=on with gcc fails.
#   - With stub compilers: Apple clang resolves auto to off without a NOTE and
#     fails PGO=on; on macOS (UNAME_S=Darwin) an LLVM clang resolves auto to off
#     without a NOTE, while PGO=on goes on to look for the profile; a --target
#     in EXTRA_CXXFLAGS or an environment CXXFLAGS, or a two-word -target in a
#     command-line CXXFLAGS, picks the profile's arch; a profile flag of the
#     user's own (-fprofile-*, -fno-profile-*, -fcs-profile-*, -fauto-profile)
#     in EXTRA_CXXFLAGS or a command-line CXXFLAGS (named directly or through a
#     variable) resolves auto to off without a NOTE, and PGO=on fails with it
#     on the command line or in the environment.
#   - The PGO id (`bwa-mem3 version`'s PGO: line) is `custom` for a build with
#     its own -fprofile-use (PGO=off included, and through a variable) and
#     empty for one with only
#     -fprofile-generate; -DBWA3_PGO_ID is on src/main.o's compile line alone.
#   - An inherited BWA_PGO_MODE is ignored at the top level (PGO= resolves
#     again) and reused, without resolving, by a recursive make.
#   - With a real LLVM clang (not macOS): a profile directory without this
#     arch's profile, or with an unreadable one, resolves auto to off with a
#     NOTE on stderr only, and fails PGO=on; a readable profile resolves auto
#     to on, with -fprofile-use on that file, -Wno-backend-plugin unless
#     PGO_WARN=1 (which adds clang's COMDAT-mismatch and missing-function
#     warnings), BWA_PGO_ID = <arch>-<sha256 prefix> and PGO_ID on it;
#     PGO=off with that readable profile resolves off without a NOTE; the
#     committed profile resolves on (EXPECT_PGO) from a checkout path with a
#     space in it.
#   - BWA_PGO_MODE=off on the command line (what pgo-generate, pgo-use,
#     profile-build and lto-build pass their inner make) wins over a resolved
#     on, and each of those four passes it.
#   - pgo-generate / pgo-use dry runs build the x86 multi-tier binary
#     (all-single) and the arm64 build on ARM (`arch=arm64 ... all`);
#     pgo-generate removes the previous raw profiles and writes them by
#     absolute path, and refuses a raw-profile path with a space (from a
#     checkout path with one, too), as pgo-merge / pgo-use refuse a
#     PGO_PROFILE_DIR with one; all three refuse an empty PGO_PROFILE_DIR
#     before any rm or sub-make; their profile flags go in
#     PGO_SUBMAKE_CXXFLAGS, which a command-line CXXFLAGS does not drop from
#     the C++, per-tier kernel, rescue kernel and link lines, and which the
#     build-flags signature records; all-single builds mimalloc when it links it
#     (checked with the system zlib-ng, so an unbuilt tree runs no vendored
#     cmake); pgo-use with clang passes no -fprofile-correction and
#     -fprofile-use on the merged file, and its pgo-merge step, run for real
#     with a stub llvm-profdata, merges the raw profiles into a temporary file
#     that becomes default.profdata, fails keeping the previous one when the
#     merger exits 0 but writes nothing, needs no llvm-profdata with only a
#     merged default.profdata, and fails, naming pgo-generate, with neither;
#     with a gcc toolchain pgo-use
#     passes -fprofile-use on the directory and -fprofile-correction, and its
#     pgo-merge, run for real, calls no llvm-profdata.
#   - make pgo-check: fails when PGO resolves off and on a non-numeric
#     PGO_STALE_MAX, and a dry run builds nothing; its log check
#     (scripts/pgo-check-log.sh), on canned logs, passes with no stale
#     function, fails with two, passes with two under a limit of 2, does not
#     count functions with no profile, and fails on a log it cannot read.
#   - pgo-clean, run for real in a stand-in checkout whose path has a space (a
#     directory of links to the tree, so a broken guard could only remove
#     links): removes the default PGO_PROFILE_DIR, and refuses PGO_DIR, ., ..,
#     an empty value, links to /, to the checkout's parent and to PGO_DIR, and
#     a `..` after a link that resolves physically to PGO_DIR.
#     `make -n clean PGO=on` with gcc succeeds (clean goals never resolve PGO).
#   - The compile lines (dry runs, on every host via UNAME_M/UNAME_S):
#     PGO_EXCLUDE (default src/fm_index_writer.cpp) compiles those TUs without
#     -fprofile-use and the rest with it, PGO_EXCLUDE= profiles them too, an
#     excluded kernel source loses the profile on each of its per-tier copies
#     in KERNEL_TIER_OBJS as well, and an entry that names no C++ source of
#     the binary fails (with a command-line OBJS, the default is not checked
#     but an entry set by the caller still is);
#     every per-tier kernel object gets -fprofile-use; on x86 src/ksw.o and
#     src/sam_encode.o are compiled without it, on arm64 with it; a
#     command-line CXXFLAGS keeps it. A target with no compile line fails.
#   - With EXPECT_PGO set (CI's clang rows set it to `on`), the committed profile
#     must resolve auto to that mode; it fails when the real-toolchain checks
#     cannot run (not LLVM clang on Linux, no llvm-profdata, or no committed
#     profile for the arch).
# scripts/pgo-train.sh is checked by pgo_train.sh.
#
# Inputs:
#   CXX, CC     — the real toolchain (default clang++ / clang)
#   EXPECT_PGO  — optional: the mode the committed profile must resolve auto to
#   MAKE        — make binary (default: make)

set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

MAKE="${MAKE:-make}"
CXX="${CXX:-clang++}"
CC="${CC:-clang}"
OS="$(uname -s)"

stub_dir="$(mktemp -d -t bwamem3-pgo-XXXXXX)"
trap 'rm -rf "$stub_dir"' EXIT

for tool in g++ gcc; do
    cat > "$stub_dir/$tool" << 'EOF'
#!/bin/sh
case "$1" in
    --version)
        echo "gcc (GCC) 15.1.0"
        echo "Copyright (C) 2025 Free Software Foundation, Inc."
        exit 0
        ;;
    -dumpversion)
        echo "15"
        exit 0
        ;;
    -dumpmachine)
        echo "x86_64-linux-gnu"
        exit 0
        ;;
esac
exit 1
EOF
    chmod +x "$stub_dir/$tool"
done

fail=0
out_file="$stub_dir/out"
err_file="$stub_dir/err"

# resolve <vars...> -- <make args...>: print the named variables (one line each,
# last lines of stdout); sets rc and leaves stdout/stderr in $out_file / $err_file.
resolve() {
    local vars=()
    while [[ $1 != -- ]]; do
        vars+=("print-$1")
        shift
    done
    shift
    rc=0
    "$MAKE" -s "${vars[@]}" ARM_TUNE= "$@" > "$out_file" 2> "$err_file" || rc=$?
}

# read_got: read stdin into the array got, one element per line, blank lines
# kept (mapfile -t, which bash 3.2, macOS's /bin/bash, lacks).
read_got() {
    local line
    got=()
    while IFS= read -r line || [[ -n $line ]]; do
        got+=("$line")
    done
}

# expect_mode <mode> <description> <make args...>
expect_mode() {
    local want=$1 what=$2 got
    shift 2
    resolve BWA_PGO_MODE -- "$@"
    got="$(tail -n 1 "$out_file")"
    if ((rc != 0)) || [[ $got != "$want" ]]; then
        echo "FAIL: $what: expected '$want' and exit 0, got '$got' (exit $rc)" >&2
        cat "$err_file" >&2
        fail=1
    else
        echo "ok: $what -> $got"
    fi
}

# expect_error <stderr substring> <description> <make args...>
expect_error() {
    local want=$1 what=$2
    shift 2
    resolve BWA_PGO_MODE -- "$@"
    if ((rc == 0)) || ! grep -qF -- "$want" "$err_file"; then
        echo "FAIL: $what: expected a failure mentioning '$want', got exit $rc" >&2
        cat "$out_file" "$err_file" >&2
        fail=1
    else
        echo "ok: $what fails ($want)"
    fi
}

# expect_note <yes|no> <description>: after expect_mode, a PGO NOTE on stderr
# (yes) or none at all (no); never on stdout.
expect_note() {
    local want=$1 what=$2
    if grep -qF "building without PGO" "$out_file"; then
        echo "FAIL: $what: the PGO NOTE leaked onto stdout" >&2
        fail=1
    elif [[ $want == yes ]] && ! grep -qF "NOTE: building without PGO" "$err_file"; then
        echo "FAIL: $what: no 'building without PGO' NOTE on stderr" >&2
        fail=1
    elif [[ $want == no ]] && grep -qF "building without PGO" "$err_file"; then
        echo "FAIL: $what: unexpected PGO NOTE on stderr" >&2
        cat "$err_file" >&2
        fail=1
    else
        echo "ok: $what: NOTE $want"
    fi
}

gcc_args=(CXX="$stub_dir/g++" CC="$stub_dir/gcc" ALLOW_UNSUPPORTED_COMPILER=1 LTO=off)

# A stand-in checkout whose path has a space: a real directory (make's CURDIR
# resolves symlinks) of links to the tree's entries. pgo-clean runs there for
# real, so its own outputs (the raw-profile directory, the PGO binaries,
# pgo-check.log) are left out: a broken guard could only remove links.
sp="$stub_dir/sp ace"
mkdir -p "$sp"
for e in * .[!.]*; do
    case $e in pgo_profiles | bwa-mem3.pgo* | pgo-check.log) continue ;; esac
    [[ -e $e ]] && ln -s "$PWD/$e" "$sp/$e"
done

expect_error "PGO must be one of" "PGO=bogus" "${gcc_args[@]}" PGO=bogus
expect_error "PGO must be one of" "PGO='auto off'" "${gcc_args[@]}" "PGO=auto off"
rc=0
PGO=1 "$MAKE" -s print-BWA_PGO_MODE ARM_TUNE= "${gcc_args[@]}" > "$out_file" 2> "$err_file" || rc=$?
if ((rc != 0)) || ! grep -qF "from the environment is not auto" "$err_file" || [[ "$(tail -n 1 "$out_file")" != off ]]; then
    echo "FAIL: PGO=1 in the environment: expected a warning and off" >&2
    cat "$out_file" "$err_file" >&2
    fail=1
else
    echo "ok: PGO=1 in the environment is ignored with a warning"
fi
expect_mode off "gcc, PGO=auto" "${gcc_args[@]}"
expect_note no "gcc, PGO=auto"
expect_mode off "gcc, PGO=off" "${gcc_args[@]}" PGO=off
expect_error "not clang" "gcc, PGO=on" "${gcc_args[@]}" PGO=on

# Apple clang and macOS, with stubs: --version and -dumpmachine answer, every
# compile fails. UNAME_S on the command line picks the platform branch.
cat > "$stub_dir/apple-clang++" << 'EOF'
#!/bin/sh
case "$1" in
    --version) echo "Apple clang version 17.0.0 (clang-1700.0.13.5)" ;;
    -dumpversion) echo "17.0.0" ;;
    -dumpmachine) echo "arm64-apple-darwin24.0.0" ;;
    *) exit 1 ;;
esac
EOF
cat > "$stub_dir/llvm-clang++" << 'EOF'
#!/bin/sh
case "$1" in
    --version) echo "clang version 19.1.7" ;;
    -dumpversion) echo "19.1.7" ;;
    -dumpmachine)
        t=x86_64-unknown-linux-gnu
        prev=
        for a in "$@"; do
            case "$a" in --target=*) t=${a#--target=} ;; esac
            [ "$prev" = -target ] && t=$a
            prev=$a
        done
        echo "$t"
        ;;
    *) exit 1 ;;
esac
EOF
chmod +x "$stub_dir/apple-clang++" "$stub_dir/llvm-clang++"
mkdir -p "$stub_dir/noprofile"
apple_args=(CXX="$stub_dir/apple-clang++" CC="$stub_dir/gcc" ALLOW_UNSUPPORTED_COMPILER=1 LTO=off UNAME_S=Linux)
expect_mode off "Apple clang, PGO=auto" "${apple_args[@]}"
expect_note no "Apple clang, PGO=auto"
expect_error "is Apple clang" "Apple clang, PGO=on" "${apple_args[@]}" PGO=on
darwin_args=(CXX="$stub_dir/llvm-clang++" CC="$stub_dir/gcc" ALLOW_UNSUPPORTED_COMPILER=1 LTO=off UNAME_S=Darwin
    "PGO_DIR=$stub_dir/noprofile")
expect_mode off "macOS, LLVM clang, PGO=auto" "${darwin_args[@]}"
expect_note no "macOS, LLVM clang, PGO=auto"
# PGO=on is allowed on macOS: it gets past the platform check to the profile.
expect_error "no committed profile" "macOS, LLVM clang, PGO=on" "${darwin_args[@]}" PGO=on
# The profile is chosen for the target a --target in EXTRA_CXXFLAGS names, not
# the compiler's default target.
resolve BWA_PGO_ARCH -- CXX="$stub_dir/llvm-clang++" CC="$stub_dir/gcc" ALLOW_UNSUPPORTED_COMPILER=1 LTO=off \
    UNAME_S=Linux "PGO_DIR=$stub_dir/noprofile" EXTRA_CXXFLAGS=--target=aarch64-unknown-linux-gnu
if ((rc != 0)) || [[ "$(tail -n 1 "$out_file")" != aarch64 ]]; then
    echo "FAIL: EXTRA_CXXFLAGS=--target=aarch64-...: expected BWA_PGO_ARCH aarch64, got '$(tail -n 1 "$out_file")' (exit $rc)" >&2
    cat "$err_file" >&2
    fail=1
else
    echo "ok: a --target in EXTRA_CXXFLAGS picks the profile's arch"
fi
# The same from CXXFLAGS in the environment (the build passes it to clang, after
# the Makefile's `+=`), and the two-word -target spelling on the command line.
rc=0
CXXFLAGS=--target=aarch64-unknown-linux-gnu "$MAKE" -s print-BWA_PGO_ARCH ARM_TUNE= CXX="$stub_dir/llvm-clang++" \
    CC="$stub_dir/gcc" ALLOW_UNSUPPORTED_COMPILER=1 LTO=off UNAME_S=Linux "PGO_DIR=$stub_dir/noprofile" \
    > "$out_file" 2> "$err_file" || rc=$?
if ((rc != 0)) || [[ "$(tail -n 1 "$out_file")" != aarch64 ]]; then
    echo "FAIL: CXXFLAGS=--target=aarch64-... in the environment: expected BWA_PGO_ARCH aarch64, got '$(tail -n 1 "$out_file")' (exit $rc)" >&2
    cat "$err_file" >&2
    fail=1
else
    echo "ok: a --target in an environment CXXFLAGS picks the profile's arch"
fi
resolve BWA_PGO_ARCH -- CXX="$stub_dir/llvm-clang++" CC="$stub_dir/gcc" ALLOW_UNSUPPORTED_COMPILER=1 LTO=off \
    UNAME_S=Linux "PGO_DIR=$stub_dir/noprofile" "CXXFLAGS=-O2 -target aarch64-unknown-linux-gnu"
if ((rc != 0)) || [[ "$(tail -n 1 "$out_file")" != aarch64 ]]; then
    echo "FAIL: CXXFLAGS='-O2 -target aarch64-...': expected BWA_PGO_ARCH aarch64, got '$(tail -n 1 "$out_file")' (exit $rc)" >&2
    cat "$err_file" >&2
    fail=1
else
    echo "ok: a two-word -target in CXXFLAGS picks the profile's arch"
fi
# Both spellings: clang takes the last target flag, so the profile must follow
# it whichever spelling comes last.
for order in "-target aarch64-unknown-linux-gnu --target=x86_64-unknown-linux-gnu:x86_64" \
    "--target=x86_64-unknown-linux-gnu -target aarch64-unknown-linux-gnu:aarch64"; do
    flags=${order%:*} want=${order##*:}
    resolve BWA_PGO_ARCH -- CXX="$stub_dir/llvm-clang++" CC="$stub_dir/gcc" ALLOW_UNSUPPORTED_COMPILER=1 LTO=off \
        UNAME_S=Linux "PGO_DIR=$stub_dir/noprofile" "CXXFLAGS=-O2 $flags"
    if ((rc != 0)) || [[ "$(tail -n 1 "$out_file")" != "$want" ]]; then
        echo "FAIL: CXXFLAGS='-O2 $flags': expected BWA_PGO_ARCH $want (the last target flag), got '$(tail -n 1 "$out_file")' (exit $rc)" >&2
        cat "$err_file" >&2
        fail=1
    else
        echo "ok: CXXFLAGS='$flags' picks the last target flag's arch ($want)"
    fi
done
# A -fprofile-* flag of the user's own in CXXFLAGS (command line or environment),
# not only in EXTRA_CXXFLAGS, keeps PGO off: the committed profile's
# -fprofile-use comes later on the compile line and would silently win. auto
# resolves to off without a NOTE (the stub cannot compile, so reaching the probe
# would print one) and PGO=on fails naming the flag.
linux_stub_args=(CXX="$stub_dir/llvm-clang++" CC="$stub_dir/gcc" ALLOW_UNSUPPORTED_COMPILER=1 LTO=off UNAME_S=Linux)
expect_mode off "command-line CXXFLAGS=-fprofile-use=x, PGO=auto" "${linux_stub_args[@]}" CXXFLAGS=-fprofile-use=x
expect_note no "command-line CXXFLAGS=-fprofile-use=x, PGO=auto"
expect_error "its own profile flags" "command-line CXXFLAGS=-fprofile-use=x, PGO=on" \
    "${linux_stub_args[@]}" CXXFLAGS=-fprofile-use=x PGO=on
rc=0
CXXFLAGS=-fprofile-use=x "$MAKE" -s print-BWA_PGO_MODE ARM_TUNE= "${linux_stub_args[@]}" PGO=on \
    > "$out_file" 2> "$err_file" || rc=$?
if ((rc == 0)) || ! grep -qF -- "its own profile flags" "$err_file"; then
    echo "FAIL: CXXFLAGS=-fprofile-use=x in the environment, PGO=on: expected a failure naming the flag, got exit $rc" >&2
    cat "$out_file" "$err_file" >&2
    fail=1
else
    echo "ok: CXXFLAGS=-fprofile-use=x in the environment, PGO=on fails (its own profile flags)"
fi
# The other spellings of a profile flag of the user's own keep it off too: the
# stub cannot compile, so a flag the check missed would reach the probe and
# print a NOTE.
for flag in -fauto-profile=x -fno-profile-instr-use -fcs-profile-generate -fprofile-sample-use=x; do
    expect_mode off "EXTRA_CXXFLAGS=$flag, PGO=auto" "${linux_stub_args[@]}" "EXTRA_CXXFLAGS=$flag"
    expect_note no "EXTRA_CXXFLAGS=$flag, PGO=auto"
done
# A profile flag CXXFLAGS names through a variable counts too: the compile
# lines expand CXXFLAGS, so it reaches clang like a literal one.
# shellcheck disable=SC2016 # a make reference, expanded by make
expect_mode off "command-line CXXFLAGS='\$(MYPROF)' with MYPROF=-fprofile-use=x, PGO=auto" \
    "${linux_stub_args[@]}" 'CXXFLAGS=$(MYPROF)' MYPROF=-fprofile-use=x
expect_note no "command-line CXXFLAGS='\$(MYPROF)' with MYPROF=-fprofile-use=x, PGO=auto"

# The PGO id the banner prints: `custom` for a build with its own profile (the
# committed one is off, PGO=off or not), nothing for an instrumented build.
# expect_id <id> <description> <make args...>
expect_id() {
    local want=$1 what=$2 got
    shift 2
    resolve PGO_ID -- "$@"
    got="$(tail -n 1 "$out_file")"
    if ((rc != 0)) || [[ $got != "$want" ]]; then
        echo "FAIL: $what: expected PGO id '$want', got '$got' (exit $rc)" >&2
        cat "$err_file" >&2
        fail=1
    else
        echo "ok: $what: PGO id '${got}'"
    fi
}
expect_id custom "EXTRA_CXXFLAGS=-fprofile-use=x (gcc)" "${gcc_args[@]}" EXTRA_CXXFLAGS=-fprofile-use=x
expect_id custom "command-line CXXFLAGS=-fprofile-instr-use=x" "${linux_stub_args[@]}" CXXFLAGS=-fprofile-instr-use=x
# shellcheck disable=SC2016 # a make reference, expanded by make
expect_id custom "command-line CXXFLAGS='\$(MYPROF)' with MYPROF=-fprofile-use=x" "${linux_stub_args[@]}" \
    'CXXFLAGS=$(MYPROF)' MYPROF=-fprofile-use=x
expect_id custom "EXTRA_CXXFLAGS=-fprofile-use=x, PGO=off" "${linux_stub_args[@]}" EXTRA_CXXFLAGS=-fprofile-use=x PGO=off
expect_id "" "EXTRA_CXXFLAGS=-fprofile-generate=x" "${linux_stub_args[@]}" EXTRA_CXXFLAGS=-fprofile-generate=x
expect_id "" "no profile flags (gcc)" "${gcc_args[@]}"

# An inherited BWA_PGO_MODE: ignored at the top level, where PGO= resolves again
# (gcc: off, no id); reused as is by a recursive make (MAKELEVEL=1).
inherit=(BWA_PGO_MODE=on BWA_PGO_PROFILE=/x/p.profdata BWA_PGO_ID=y)
rc=0
env "${inherit[@]}" "$MAKE" -s print-BWA_PGO_MODE print-BWA_PGO_ID ARM_TUNE= "${gcc_args[@]}" \
    > "$out_file" 2> "$err_file" || rc=$?
read_got < <(tail -n 2 "$out_file")
if ((rc != 0)) || [[ ${got[0]:-} != off || -n ${got[1]:-} ]]; then
    echo "FAIL: an inherited BWA_PGO_MODE=on at the top level: expected off and no id, got '${got[*]:-}' (exit $rc)" >&2
    cat "$err_file" >&2
    fail=1
else
    echo "ok: an inherited BWA_PGO_MODE is ignored at the top level"
fi
rc=0
env "${inherit[@]}" MAKELEVEL=1 "$MAKE" -s print-BWA_PGO_MODE print-BWA_PGO_ID print-PGO_CXXFLAGS ARM_TUNE= \
    "${gcc_args[@]}" > "$out_file" 2> "$err_file" || rc=$?
read_got < <(tail -n 3 "$out_file")
if ((rc != 0)) || [[ ${got[0]:-} != on || ${got[1]:-} != y || ${got[2]:-} != *"-fprofile-use=/x/p.profdata"* ]]; then
    echo "FAIL: an inherited BWA_PGO_MODE=on in a recursive make: expected on, y and -fprofile-use=/x/p.profdata, got '${got[*]:-}' (exit $rc)" >&2
    cat "$err_file" >&2
    fail=1
else
    echo "ok: a recursive make reuses the inherited BWA_PGO_MODE"
fi

# Sub-make lines (dry run; a $(MAKE) line runs under -n, so MAKE is replaced by
# a probe that prints its arguments). pgo-generate / pgo-use build the default
# build: the multi-tier all-single on x86, `arch=arm64 ... all` on ARM (both
# checked on every host through UNAME_M). profile-build and lto-build build
# without the committed profile too.
# sub_line <target> <make args...>: the last SUBMAKE line of a dry run.
sub_line() {
    local target=$1
    shift
    grep -E '^SUBMAKE ' <<< "$("$MAKE" -n "$target" "CXX=$CXX" "CC=$CC" LTO=off 'MAKE=echo SUBMAKE' "$@" 2>&1)" | tail -n 1 || true
}
for target in pgo-generate pgo-use profile-build lto-build; do
    sub=$(sub_line "$target")
    if ! grep -qE -- '(^| )BWA_PGO_MODE=off( |$)' <<< "$sub"; then
        echo "FAIL: $target: its sub-make does not get BWA_PGO_MODE=off" >&2
        echo "  $sub" >&2
        fail=1
    else
        echo "ok: $target sub-make: BWA_PGO_MODE=off"
    fi
done
for target in pgo-generate pgo-use; do
    x86=$(sub_line "$target" UNAME_M=x86_64 UNAME_S=Linux)
    arm=$(sub_line "$target" UNAME_M=aarch64 UNAME_S=Linux)
    if ! grep -qE -- ' all-single$' <<< "$x86"; then
        echo "FAIL: $target: the default x86 build is not the multi-tier all-single" >&2
        echo "  $x86" >&2
        fail=1
    elif ! grep -qE -- '(^| )arch=arm64( |$)' <<< "$arm" || ! grep -qE -- ' all$' <<< "$arm"; then
        echo "FAIL: $target: the default ARM build is not arch=arm64 ... all" >&2
        echo "  $arm" >&2
        fail=1
    else
        echo "ok: $target sub-make: the default build on x86 (all-single) and ARM (arch=arm64 all)"
    fi
done
# pgo-generate starts from an empty raw-profile directory (a previous build's
# .profraw files would otherwise be merged in) and writes it by absolute path.
gen_out=$("$MAKE" -n pgo-generate "CXX=$CXX" "CC=$CC" LTO=off 'MAKE=echo SUBMAKE' 2>&1) || true
if ! grep -qE -- '^rm -f .* pgo_profiles/\*\.profraw pgo_profiles/default\.profdata$' <<< "$gen_out" \
    || ! grep -qF -- "PGO_SUBMAKE_CXXFLAGS=-fprofile-generate=$PWD/pgo_profiles" <<< "$gen_out"; then
    echo "FAIL: pgo-generate: expected it to remove pgo_profiles/*.profraw and default.profdata and pass PGO_SUBMAKE_CXXFLAGS=-fprofile-generate=$PWD/pgo_profiles" >&2
    echo "$gen_out" >&2
    fail=1
else
    echo "ok: pgo-generate clears the old raw profiles and writes them by absolute path"
fi
# The raw-profile path goes onto every compile line unquoted: pgo-generate
# refuses one with a space, the default one from a checkout path with a space
# included, and pgo-merge / pgo-use refuse a PGO_PROFILE_DIR with one.
# expect_space_refusal <description> <make args...>
expect_space_refusal() {
    local what=$1 out rc=0
    shift
    out=$("$MAKE" -n "$@" "CXX=$CXX" "CC=$CC" LTO=off 'MAKE=echo SUBMAKE' 2>&1) || rc=$?
    if ((rc == 0)) || ! grep -qF -- "holds whitespace" <<< "$out" || grep -q '^SUBMAKE ' <<< "$out"; then
        echo "FAIL: $what: expected a refusal naming the whitespace before any sub-make (exit $rc)" >&2
        echo "$out" >&2
        fail=1
    else
        echo "ok: $what is refused"
    fi
}
expect_space_refusal "pgo-generate, PGO_PROFILE_DIR='a b'" pgo-generate "PGO_PROFILE_DIR=a b"
expect_space_refusal "pgo-generate from a checkout path with a space" -C "$sp" pgo-generate
expect_space_refusal "pgo-use, PGO_PROFILE_DIR='a b'" pgo-use "PGO_PROFILE_DIR=a b"
# An empty PGO_PROFILE_DIR is refused too, before pgo-generate's rm (whose
# operands would be /*.profraw and /default.profdata) or any sub-make.
for target in pgo-generate pgo-merge pgo-use; do
    rc=0
    out=$("$MAKE" -n "$target" "CXX=$CXX" "CC=$CC" LTO=off 'MAKE=echo SUBMAKE' PGO_PROFILE_DIR= 2>&1) || rc=$?
    if ((rc == 0)) || ! grep -qF -- "PGO_PROFILE_DIR is empty" <<< "$out" || grep -qE '^(SUBMAKE |rm )' <<< "$out"; then
        echo "FAIL: $target, PGO_PROFILE_DIR=: expected a refusal before any rm or sub-make (exit $rc)" >&2
        echo "$out" >&2
        fail=1
    else
        echo "ok: $target, an empty PGO_PROFILE_DIR is refused"
    fi
done
# pgo-generate and pgo-use pass their profile flags in PGO_SUBMAKE_CXXFLAGS,
# which every C++ compile line of the binary and its link carry after CXXFLAGS:
# a command-line CXXFLAGS (which replaces the Makefile's, EXTRA_CXXFLAGS with
# it) must not drop them from any of those lines.
sub_cxx=(LTO=off BWA_PGO_MODE=off PGO_SUBMAKE_CXXFLAGS=-fprofile-generate=/x/prof CXXFLAGS=-O2
    USE_MIMALLOC=0 ZLIBNG_USE_VENDORED=0 'MAKE=echo SUBMAKE' UNAME_M=x86_64 UNAME_S=Linux)
sub_out=$("$MAKE" -n -B all-single "${sub_cxx[@]}" 2>&1) || true
for o in src/bwamem.o src/main.o src/kswv.avx2.o src/rescue_band_avx512.o bwa-mem3; do
    line=$(grep -E -- " -o $o$" <<< "$sub_out" | tail -n 1) || true
    if [[ -z $line ]] || ! grep -qF -- "-fprofile-generate=/x/prof" <<< "$line"; then
        echo "FAIL: PGO_SUBMAKE_CXXFLAGS with a command-line CXXFLAGS: missing from the $o line" >&2
        echo "  ${line:-<no line>}" >&2
        fail=1
    else
        echo "ok: PGO_SUBMAKE_CXXFLAGS reaches the $o line under a command-line CXXFLAGS"
    fi
done
# all-single (pgo-generate / pgo-use's x86 goal, which `single` also reaches)
# links mimalloc, so it must build it on a tree that has not built it yet.
# ZLIBNG_USE_VENDORED=0: on an unbuilt tree the vendored zlib-ng's `cd build &&
# cmake` line (it holds $(MAKE), so it runs under -n) would fail first. The
# mimalloc rule's cmake and stamp steps are skipped under -n, so the dry run
# shows the rule by its first line, the empty-submodule guard on MIMALLOC_SRC
# (a stand-in path here), which must come before the bwa-mem3 link; with
# USE_MIMALLOC=0 it must not appear at all.
# mimalloc_lines <USE_MIMALLOC>: the line numbers of the guard and the link.
mimalloc_lines() {
    local out
    out=$("$MAKE" -n all-single "CXX=$CXX" "CC=$CC" LTO=off PGO=off "USE_MIMALLOC=$1" ZLIBNG_USE_VENDORED=0 \
        "MIMALLOC_SRC=$stub_dir/nomimalloc-src" "MIMALLOC_BUILD=$stub_dir/nomimalloc" 'MAKE=echo SUBMAKE' 2>&1) || true
    mi_guard=$(grep -nF -- "$stub_dir/nomimalloc-src is empty" <<< "$out" | head -n 1 | cut -d: -f1) || true
    mi_link=$(grep -nE -- ' -o bwa-mem3$' <<< "$out" | tail -n 1 | cut -d: -f1) || true
}
mimalloc_lines 1
if [[ -z $mi_guard || -z $mi_link ]] || ((mi_guard >= mi_link)); then
    echo "FAIL: all-single does not build mimalloc before linking it (guard line ${mi_guard:-none}, link line ${mi_link:-none})" >&2
    fail=1
else
    mimalloc_lines 0
    if [[ -n $mi_guard || -z $mi_link ]]; then
        echo "FAIL: all-single with USE_MIMALLOC=0: expected the link and no mimalloc build (guard line ${mi_guard:-none}, link line ${mi_link:-none})" >&2
        fail=1
    else
        echo "ok: all-single builds mimalloc before linking it (and not with USE_MIMALLOC=0)"
    fi
fi
# Compile lines: BWA_PGO_MODE=on on the command line skips the toolchain
# resolution, so these dry runs need no real profile. UNAME_M/UNAME_S pick the
# x86 or arm64 branch on any host.
pgo_on=(LTO=off BWA_PGO_MODE=on BWA_PGO_PROFILE=/nonexistent/p.profdata BWA_PGO_ID=t-0)
x86=(UNAME_M=x86_64 UNAME_S=Linux)
arm=(UNAME_M=aarch64 UNAME_S=Linux)
# excl_line <object> <make args...>: how many times the object's compile line
# (the one ending in `-o <object>`) carries -fprofile-use on the profile above,
# so 0 means the line is there without it. With no such line it prints
# `missing`, which no check accepts.
excl_line() {
    local obj=$1 line
    shift
    line=$(grep -E -- " -o $obj$" <<< "$("$MAKE" -n -B "$obj" "${pgo_on[@]}" "$@" 2>&1)" | tail -n 1) || true
    if [[ -z $line ]]; then
        echo missing
    else
        grep -c -- "-fprofile-use=/nonexistent/p.profdata" <<< "$line" || true
    fi
}
# expect_excl <count> <description> <object> <make args...>
expect_excl() {
    local want=$1 what=$2 got
    shift 2
    got=$(excl_line "$@")
    if [[ $got != "$want" ]]; then
        echo "FAIL: $what: expected -fprofile-use $want time(s) on the $1 compile line, got $got" >&2
        fail=1
    else
        echo "ok: $what"
    fi
}
expect_excl missing "a target with no compile line is reported, not counted as unprofiled" src/nonexistent.o
# PGO_EXCLUDE: the index writer is compiled without the profile by default, the
# rest with it; PGO_EXCLUDE= profiles it too.
expect_excl 0 "PGO_EXCLUDE default: src/fm_index_writer.o without the profile" src/fm_index_writer.o
expect_excl 1 "src/bwamem.o with the profile" src/bwamem.o
expect_excl 1 "PGO_EXCLUDE=: src/fm_index_writer.o with the profile" src/fm_index_writer.o PGO_EXCLUDE=
# The per-tier kernel objects (BASE_CXXFLAGS, not CXXFLAGS) get the profile, and
# an excluded kernel source loses it on its per-tier copies as well.
# The tiers come from the Makefile's KERNEL_TIER_OBJS, so a tier added there is
# checked here too.
resolve KERNEL_TIER_OBJS -- "${pgo_on[@]}" "${x86[@]}"
read -r -a tier_objs <<< "$(tail -n 1 "$out_file")"
kswv_tiers=0
for o in "${tier_objs[@]}"; do
    case $o in
        src/kswv.*.o)
            kswv_tiers=$((kswv_tiers + 1))
            expect_excl 1 "x86 per-tier kernel object $o with the profile" "$o" "${x86[@]}"
            expect_excl 0 "PGO_EXCLUDE=src/kswv.cpp: $o without the profile" "$o" "${x86[@]}" PGO_EXCLUDE=src/kswv.cpp
            ;;
        *) expect_excl 1 "x86 per-tier kernel object $o with the profile" "$o" "${x86[@]}" ;;
    esac
done
if ((kswv_tiers < 5)); then
    echo "FAIL: KERNEL_TIER_OBJS lists $kswv_tiers per-tier src/kswv objects on x86, expected at least 5" >&2
    fail=1
fi
expect_excl 1 "x86 AVX-512BW rescue kernel src/rescue_band_avx512.o with the profile" src/rescue_band_avx512.o "${x86[@]}"
expect_excl 0 "PGO_EXCLUDE=src/kswv.cpp: src/kswv.o without the profile" src/kswv.o "${x86[@]}" PGO_EXCLUDE=src/kswv.cpp
# An entry spelled other than src/<name>.cpp would match no object: it fails.
for bad_excl in fm_index_writer.cpp src/fm_index_writer.o src/no_such_source.cpp; do
    expect_error "PGO_EXCLUDE names no C++ source" "PGO_EXCLUDE=$bad_excl" "${gcc_args[@]}" "PGO_EXCLUDE=$bad_excl"
done
# A caller that replaces OBJS (a fixture linking stand-in objects) is not held
# to the default PGO_EXCLUDE, but an entry it sets itself is still checked.
expect_mode off "the default PGO_EXCLUDE with a command-line OBJS" "${gcc_args[@]}" "OBJS=$stub_dir/stand-in.o"
expect_error "PGO_EXCLUDE names no C++ source" "PGO_EXCLUDE=src/no_such_source.cpp with a command-line OBJS" \
    "${gcc_args[@]}" "OBJS=$stub_dir/stand-in.o" PGO_EXCLUDE=src/no_such_source.cpp
# A command-line CXXFLAGS replaces the Makefile's CXXFLAGS, not the profile.
expect_excl 1 "a command-line CXXFLAGS keeps the profile on src/bwamem.o" src/bwamem.o CXXFLAGS=-O2
# x86: the unsuffixed ksw and sam_encode objects (not linked into the multi-tier
# binary) are compiled without the profile; on arm64 they are the real ones.
expect_excl 0 "x86 src/ksw.o without the profile" src/ksw.o "${x86[@]}"
expect_excl 0 "x86 src/sam_encode.o without the profile" src/sam_encode.o "${x86[@]}"
expect_excl 1 "arm64 src/ksw.o with the profile" src/ksw.o "${arm[@]}"
expect_excl 1 "arm64 src/sam_encode.o with the profile" src/sam_encode.o "${arm[@]}"
# The PGO: banner line: src/main.o's compile line names the resolved profile id.
id_line=$(grep -E -- ' -o src/main\.o$' <<< "$("$MAKE" -n -B src/main.o "${pgo_on[@]}" 2>&1)" | tail -n 1) || true
if ! grep -qF -- "-DBWA3_PGO_ID='\"t-0\"'" <<< "$id_line"; then
    echo "FAIL: src/main.o's compile line does not name the profile id t-0" >&2
    echo "  $id_line" >&2
    fail=1
else
    echo "ok: src/main.o's compile line names the profile id"
fi
other_line=$(grep -E -- ' -o src/bwamem\.o$' <<< "$("$MAKE" -n -B src/bwamem.o "${pgo_on[@]}" 2>&1)" | tail -n 1) || true
if [[ -z $other_line ]] || grep -qF -- "-DBWA3_PGO_ID" <<< "$other_line"; then
    echo "FAIL: src/bwamem.o's compile line carries -DBWA3_PGO_ID (only src/main.cpp reads it), or is missing" >&2
    echo "  $other_line" >&2
    fail=1
else
    echo "ok: only src/main.o's compile line carries the profile id"
fi
custom_line=$(grep -E -- ' -o src/main\.o$' <<< "$("$MAKE" -n -B src/main.o "${gcc_args[@]}" EXTRA_CXXFLAGS=-fprofile-use=x 2>&1)" | tail -n 1) || true
if ! grep -qF -- "-DBWA3_PGO_ID='\"custom\"'" <<< "$custom_line"; then
    echo "FAIL: with EXTRA_CXXFLAGS=-fprofile-use=x, src/main.o's compile line does not name the profile custom" >&2
    echo "  $custom_line" >&2
    fail=1
else
    echo "ok: a build with its own -fprofile-use names its profile custom on src/main.o"
fi
# The .build-flags stamp: switching the mode, or PGO_EXCLUDE, changes the
# signature, so an incremental build recompiles every object.
resolve FLAGS_SIG -- "${pgo_on[@]}"
sig_on=$(tail -n 1 "$out_file")
resolve FLAGS_SIG -- LTO=off BWA_PGO_MODE=off
sig_off=$(tail -n 1 "$out_file")
resolve FLAGS_SIG -- "${pgo_on[@]}" PGO_EXCLUDE=
sig_noexcl=$(tail -n 1 "$out_file")
resolve FLAGS_SIG -- "${pgo_on[@]}" BWA_PGO_ID=t-1
sig_newid=$(tail -n 1 "$out_file")
resolve FLAGS_SIG -- LTO=off BWA_PGO_MODE=off PGO_SUBMAKE_CXXFLAGS=-fprofile-generate=/x/prof
sig_sub=$(tail -n 1 "$out_file")
if [[ -z $sig_on || $sig_on == "$sig_off" || $sig_on == "$sig_noexcl" || $sig_on == "$sig_newid" || $sig_off == "$sig_sub" ]]; then
    echo "FAIL: the build-flags signature does not change with BWA_PGO_MODE, PGO_EXCLUDE, the profile id or PGO_SUBMAKE_CXXFLAGS" >&2
    fail=1
else
    echo "ok: the build-flags signature changes with BWA_PGO_MODE, PGO_EXCLUDE, the profile id (a refreshed profile) and PGO_SUBMAKE_CXXFLAGS"
fi
if "$CXX" --version 2> /dev/null | head -1 | grep -q clang; then
    out=$("$MAKE" -n pgo-use "CXX=$CXX" "CC=$CC" LTO=off 'MAKE=echo SUBMAKE' 2>&1) || true
    if grep -qF -- '-fprofile-correction' <<< "$out" || ! grep -qF -- 'PGO_SUBMAKE_CXXFLAGS=-fprofile-use=pgo_profiles/default.profdata' <<< "$out"; then
        echo "FAIL: pgo-use with clang: expected PGO_SUBMAKE_CXXFLAGS=-fprofile-use=<dir>/default.profdata and no -fprofile-correction" >&2
        echo "$out" >&2
        fail=1
    else
        echo "ok: pgo-use with clang passes no -fprofile-correction"
    fi
    # Its inner make builds without the committed profile, so pgo-use names
    # its own profile for the banner.
    if ! grep -qF -- "PGO_ID_CXXFLAGS=-DBWA3_PGO_ID='\"custom\"'" <<< "$out"; then
        echo "FAIL: pgo-use does not name its profile 'custom' for the PGO: banner line" >&2
        echo "$out" >&2
        fail=1
    else
        echo "ok: pgo-use names its profile 'custom' for the PGO: banner line"
    fi
    # pgo-merge (pgo-use's first step), run for real against a stub
    # llvm-profdata that records its arguments: it must merge every raw
    # profile into <dir>/default.profdata.
    mdir="$stub_dir/merge"
    mkdir -p "$mdir/prof"
    : > "$mdir/prof/a.profraw"
    : > "$mdir/prof/b.profraw"
    # The stub writes the output it is asked for ($3 of `merge -o OUT ...`);
    # the merge goes to a temporary file that replaces default.profdata.
    cat > "$mdir/llvm-profdata" << EOF
#!/bin/sh
echo "\$*" > "$mdir/args"
echo merged > "\$3"
EOF
    # Its negative control: exits 0 and writes nothing.
    cat > "$mdir/llvm-profdata-nothing" << EOF
#!/bin/sh
echo "\$*" > "$mdir/args"
EOF
    chmod +x "$mdir/llvm-profdata" "$mdir/llvm-profdata-nothing"
    rc=0
    "$MAKE" -s pgo-merge "CXX=$CXX" "CC=$CC" LTO=off "LLVM_PROFDATA=$mdir/llvm-profdata" \
        "PGO_PROFILE_DIR=$mdir/prof" > "$out_file" 2> "$err_file" || rc=$?
    args=$(cat "$mdir/args" 2> /dev/null || true)
    tmp_out=${args#merge -o }
    tmp_out=${tmp_out%% *}
    if ((rc != 0)) || [[ $args != "merge -o $mdir/prof/default.profdata.tmp."*" $mdir/prof/a.profraw $mdir/prof/b.profraw" ]] \
        || [[ "$(cat "$mdir/prof/default.profdata" 2> /dev/null)" != merged || -e $tmp_out ]]; then
        echo "FAIL: pgo-merge: expected llvm-profdata to merge a.profraw and b.profraw into a temporary file that becomes default.profdata; got '$args' (exit $rc)" >&2
        cat "$err_file" >&2
        fail=1
    else
        echo "ok: pgo-merge merges the raw profiles with llvm-profdata into default.profdata"
    fi
    # A merge that exits 0 but writes no profile fails, and leaves the previous
    # default.profdata as it was.
    rc=0
    "$MAKE" -s pgo-merge "CXX=$CXX" "CC=$CC" LTO=off "LLVM_PROFDATA=$mdir/llvm-profdata-nothing" \
        "PGO_PROFILE_DIR=$mdir/prof" > "$out_file" 2> "$err_file" || rc=$?
    if ((rc == 0)) || ! grep -qF "wrote no profile" "$err_file" \
        || [[ "$(cat "$mdir/prof/default.profdata" 2> /dev/null)" != merged ]] \
        || compgen -G "$mdir/prof/default.profdata.tmp.*" > /dev/null; then
        echo "FAIL: pgo-merge with a merger that writes nothing: expected a failure with the previous default.profdata kept (exit $rc)" >&2
        cat "$err_file" >&2
        fail=1
    else
        echo "ok: pgo-merge fails when the merge writes no profile, keeping the previous one"
    fi
    # A merged default.profdata with no raw profile needs no llvm-profdata: a
    # clang whose llvm-profdata cannot be found (major 999) still passes.
    mkdir -p "$mdir/merged"
    echo merged > "$mdir/merged/default.profdata"
    cat > "$mdir/clang999" << 'EOF'
#!/bin/sh
case "$1" in
    --version) echo "clang version 999.0.0" ;;
    -dumpversion) echo "999.0.0" ;;
    -dumpmachine) echo "x86_64-unknown-linux-gnu" ;;
    *) exit 1 ;;
esac
EOF
    chmod +x "$mdir/clang999"
    rc=0
    "$MAKE" -s pgo-merge "CXX=$mdir/clang999" "CC=$stub_dir/gcc" ALLOW_UNSUPPORTED_COMPILER=1 LTO=off PGO=off \
        "PGO_PROFILE_DIR=$mdir/merged" > "$out_file" 2> "$err_file" || rc=$?
    if ((rc != 0)); then
        echo "FAIL: pgo-merge with only a merged default.profdata: expected success without looking up llvm-profdata (exit $rc)" >&2
        cat "$err_file" >&2
        fail=1
    else
        echo "ok: pgo-merge with only a merged default.profdata needs no llvm-profdata"
    fi
    # With nothing to merge it fails, naming pgo-generate, before pgo-use
    # removes any object.
    mkdir -p "$mdir/none"
    rm -f "$mdir/args"
    rc=0
    "$MAKE" -s pgo-merge "CXX=$CXX" "CC=$CC" LTO=off "LLVM_PROFDATA=$mdir/llvm-profdata" \
        "PGO_PROFILE_DIR=$mdir/none" > "$out_file" 2> "$err_file" || rc=$?
    if ((rc == 0)) || ! grep -qF "run make pgo-generate" "$err_file" || [[ -e $mdir/args ]]; then
        echo "FAIL: pgo-merge with no raw profile: expected a failure naming pgo-generate, with no merge (exit $rc)" >&2
        cat "$err_file" >&2
        fail=1
    else
        echo "ok: pgo-merge with no raw profile fails, naming pgo-generate"
    fi
else
    echo "SKIP: pgo-use / pgo-merge with clang: CXX=$CXX is not clang"
fi
# pgo-use with GCC: -fprofile-use on the directory (GCC reads its .gcda files
# there) plus GCC's -fprofile-correction, and its pgo-merge step, run for real,
# calls no llvm-profdata.
gcc_sub=$(sub_line pgo-use "${gcc_args[@]}")
if ! grep -qE -- '(^| )PGO_SUBMAKE_CXXFLAGS=-fprofile-use=pgo_profiles -fprofile-correction( |"|$)' <<< "$gcc_sub"; then
    echo "FAIL: pgo-use with gcc: expected PGO_SUBMAKE_CXXFLAGS=-fprofile-use=pgo_profiles -fprofile-correction on its sub-make" >&2
    echo "  $gcc_sub" >&2
    fail=1
else
    echo "ok: pgo-use with gcc passes -fprofile-use on the directory and -fprofile-correction"
fi
gdir="$stub_dir/gcc-merge"
mkdir -p "$gdir/prof"
: > "$gdir/prof/a.profraw"
printf '#!/bin/sh\necho called > "%s/called"\n' "$gdir" > "$gdir/llvm-profdata"
chmod +x "$gdir/llvm-profdata"
rc=0
"$MAKE" -s pgo-merge "${gcc_args[@]}" "LLVM_PROFDATA=$gdir/llvm-profdata" "PGO_PROFILE_DIR=$gdir/prof" \
    > "$out_file" 2> "$err_file" || rc=$?
if ((rc != 0)) || [[ -e $gdir/called ]]; then
    echo "FAIL: pgo-merge with gcc: expected success without calling llvm-profdata (exit $rc)" >&2
    cat "$err_file" >&2
    fail=1
else
    echo "ok: pgo-merge with gcc merges nothing"
fi

# make pgo-check: its refusals (stub gcc args, so nothing here needs a real
# profile), then its log check, scripts/pgo-check-log.sh, on canned logs.
logs="$stub_dir/logs"
mkdir -p "$logs"
printf 'clean build\n' > "$logs/clean"
{
    echo "warning: src/a.cpp: function control flow change detected (hash mismatch) _Z1fi Hash = 1 [-Wbackend-plugin]"
    echo "warning: src/b.cpp: function control flow change detected (hash mismatch) _Z1gi Hash = 2 [-Wbackend-plugin]"
    echo "warning: src/c.cpp: function control flow change detected (hash mismatch) _Z1fi Hash = 1 [-Wbackend-plugin]"
    echo "warning: src/d.cpp: no profile data available for function _Z5newfni Hash = 3 [-Wbackend-plugin]"
} > "$logs/stale2"
# expect_check <pass|fail> <output substring> <description> <command...>
expect_check() {
    local want=$1 msg=$2 what=$3 bad=0
    shift 3
    rc=0
    "$@" > "$out_file" 2> "$err_file" || rc=$?
    if [[ $want == pass ]]; then
        ((rc == 0)) || bad=1
    else
        ((rc != 0)) || bad=1
    fi
    grep -qF -- "$msg" "$out_file" "$err_file" || bad=1
    if ((bad)); then
        echo "FAIL: pgo-check, $what: expected it to $want with '$msg' in its output (exit $rc)" >&2
        cat "$out_file" "$err_file" >&2
        fail=1
    else
        echo "ok: pgo-check, $what"
    fi
}
check_make=("$MAKE" -s pgo-check ARM_TUNE= "${gcc_args[@]}")
check_log=(bash scripts/pgo-check-log.sh)
expect_check fail "PGO resolves to off" "PGO resolving off (gcc)" "${check_make[@]}"
expect_check fail "must be a non-negative integer" "PGO_STALE_MAX=none" "${check_make[@]}" PGO_STALE_MAX=none
expect_check fail "must be a non-negative integer" "PGO_STALE_MAX empty" "${check_make[@]}" PGO_STALE_MAX=
expect_check pass "0 function(s) with a stale profile" "no stale function" "${check_log[@]}" "$logs/clean" 0
expect_check fail "cannot read" "an unreadable log" "${check_log[@]}" "$logs/nonexistent" 0
# A directory passes a readability test but is no log: refused, not read as one
# with no stale functions.
expect_check fail "cannot read" "a directory as the log" "${check_log[@]}" "$logs" 0
expect_check fail "2 function(s) with a stale profile" "two stale functions" "${check_log[@]}" "$logs/stale2" 0
expect_check fail "refreshing-the-committed-profiles" "two stale functions: the failure points to the refresh recipe" \
    "${check_log[@]}" "$logs/stale2" 0
expect_check pass "1 function(s) with no profile" "two stale functions, a limit of 2" "${check_log[@]}" "$logs/stale2" 2
expect_check pass "limit 8" "a limit with a leading zero is decimal" "${check_log[@]}" "$logs/stale2" 08
expect_check fail "must be a non-negative integer" "a limit of none" "${check_log[@]}" "$logs/clean" none
# A dry run must not run the inner build (it would overwrite pgo-check.log).
saved_log=
if [[ -e pgo-check.log ]]; then
    saved_log="$stub_dir/pgo-check.log.saved"
    cp -p pgo-check.log "$saved_log"
fi
dry=$("$MAKE" -n pgo-check LTO=off BWA_PGO_MODE=on BWA_PGO_PROFILE=/nonexistent/p.profdata BWA_PGO_ID=t-0 "CXX=$CXX" "CC=$CC" 'MAKE=echo SUBMAKE' 2>&1) || true
if [[ -n $saved_log ]]; then mv -f "$saved_log" pgo-check.log; else rm -f pgo-check.log; fi
if grep -qF -- 'PGO_WARN=1' <<< "$dry"; then
    echo "FAIL: make -n pgo-check runs the inner PGO_WARN=1 build" >&2
    echo "$dry" >&2
    fail=1
else
    echo "ok: make -n pgo-check builds nothing"
fi

# pgo-clean removes PGO_PROFILE_DIR with rm -rf. Run for real in the stand-in
# checkout, whose entries are links (removing one removes only the link), and
# with / reached only through a link.
ln -s / "$sp/root-link"
ln -s .. "$sp/up-link"
ln -s pgo "$sp/pgo-link"
# expect_clean_refusal <description> <make args...>
expect_clean_refusal() {
    local what=$1 rc=0
    shift
    "$MAKE" -C "$sp" -s pgo-clean "$@" > "$out_file" 2> "$err_file" || rc=$?
    if ((rc == 0)) || ! grep -qF "refusing" "$err_file" || [[ ! -e $sp/pgo || ! -e $sp/Makefile ]] \
        || [[ ! -L $sp/root-link || ! -L $sp/up-link || ! -L $sp/pgo-link ]]; then
        echo "FAIL: pgo-clean, $what: expected a refusal with everything kept (exit $rc)" >&2
        cat "$out_file" "$err_file" >&2
        fail=1
    else
        echo "ok: pgo-clean refuses $what"
    fi
}
expect_clean_refusal "PGO_PROFILE_DIR=PGO_DIR" PGO_PROFILE_DIR=pgo
expect_clean_refusal "a link to PGO_DIR" PGO_PROFILE_DIR=pgo-link
expect_clean_refusal "PGO_PROFILE_DIR=." PGO_PROFILE_DIR=.
expect_clean_refusal "PGO_PROFILE_DIR=.." PGO_PROFILE_DIR=..
expect_clean_refusal "a link to /" PGO_PROFILE_DIR=root-link
expect_clean_refusal "a link to the checkout's parent" PGO_PROFILE_DIR=up-link
expect_clean_refusal "an empty PGO_PROFILE_DIR" PGO_PROFILE_DIR=
# A `..` after a link is resolved physically, as rm resolves it: with PGO_DIR
# d1/keep and l a link to d1/d2, l/../keep is PGO_DIR (a plain cd would read it
# as ./keep, a harmless directory, and let rm remove PGO_DIR).
mkdir -p "$sp/d1/d2" "$sp/d1/keep" "$sp/keep"
ln -s d1/d2 "$sp/l"
expect_clean_refusal "a .. after a link that resolves to PGO_DIR" PGO_DIR=d1/keep PGO_PROFILE_DIR=l/../keep
if [[ ! -d $sp/d1/keep ]]; then
    echo "FAIL: pgo-clean removed PGO_DIR through l/../keep" >&2
    fail=1
fi
rm -rf "$sp/d1" "$sp/keep" "$sp/l"
# The default directory, in a checkout path with a space, is removed.
mkdir -p "$sp/pgo_profiles"
: > "$sp/pgo_profiles/a.profraw"
rc=0
"$MAKE" -C "$sp" -s pgo-clean > "$out_file" 2> "$err_file" || rc=$?
if ((rc != 0)) || [[ -e $sp/pgo_profiles ]]; then
    echo "FAIL: pgo-clean from a checkout path with a space: expected the default PGO_PROFILE_DIR removed (exit $rc)" >&2
    cat "$err_file" >&2
    fail=1
else
    echo "ok: pgo-clean removes the default PGO_PROFILE_DIR from a checkout path with a space"
fi
rm -f "$sp/root-link" "$sp/up-link" "$sp/pgo-link"
# Clean goals never resolve PGO, so PGO=on with gcc does not fail them.
rc=0
"$MAKE" -n clean PGO=on "${gcc_args[@]}" > "$out_file" 2> "$err_file" || rc=$?
if ((rc != 0)); then
    echo "FAIL: make -n clean PGO=on with gcc: expected success (exit $rc)" >&2
    cat "$err_file" >&2
    fail=1
else
    echo "ok: make clean with PGO=on and gcc does not resolve PGO"
fi

kind=$("$CXX" --version 2> /dev/null | head -1 || true)
if [[ $kind != *clang* || $kind == *"Apple clang"* || $OS == Darwin ]]; then
    if [[ -n ${EXPECT_PGO:-} ]]; then
        echo "FAIL: EXPECT_PGO=$EXPECT_PGO requires LLVM clang on Linux (CXX=$CXX: ${kind:-not found}, $OS)" >&2
        fail=1
    else
        echo "SKIP: profile checks need LLVM clang on Linux (CXX=$CXX: ${kind:-not found}, $OS)"
    fi
    # macOS with LLVM clang: PGO=on forces the committed profile.
    if [[ $OS == Darwin && $kind == *clang* && $kind != *"Apple clang"* ]]; then
        expect_mode on "macOS, LLVM clang, PGO=on, committed profile" CXX="$CXX" CC="$CC" LTO=off PGO=on
    fi
else
    real=(CXX="$CXX" CC="$CC" LTO=off)
    arch=$("$CXX" -dumpmachine | cut -d- -f1)
    [[ $arch == arm64 ]] && arch=aarch64
    expect_mode off "ASAN=1" "${real[@]}" ASAN=1
    expect_note no "ASAN=1"
    expect_mode off "EXTRA_CXXFLAGS=-fprofile-use=x" "${real[@]}" EXTRA_CXXFLAGS=-fprofile-use=x
    expect_note no "EXTRA_CXXFLAGS=-fprofile-use=x"

    empty="$stub_dir/empty"
    mkdir -p "$empty"
    expect_mode off "no profile for $arch" "${real[@]}" "PGO_DIR=$empty"
    expect_note yes "no profile for $arch"
    expect_error "no committed profile" "no profile for $arch, PGO=on" "${real[@]}" "PGO_DIR=$empty" PGO=on

    bad="$stub_dir/bad"
    mkdir -p "$bad"
    printf 'not a profile\n' > "$bad/$arch.profdata"
    expect_mode off "unreadable profile" "${real[@]}" "PGO_DIR=$bad"
    expect_note yes "unreadable profile"
    expect_error "cannot read" "unreadable profile, PGO=on" "${real[@]}" "PGO_DIR=$bad" PGO=on

    # A readable profile: train nothing, just merge an empty-function profile
    # from a tiny instrumented program, so this check needs no committed file.
    good="$stub_dir/good"
    mkdir -p "$good"
    pd=$(bash scripts/find-llvm-profdata.sh "$CXX" 2> /dev/null) || pd=
    if [[ -z $pd ]] || ! command -v "$pd" > /dev/null 2>&1; then
        if [[ -n ${EXPECT_PGO:-} ]]; then
            echo "FAIL: EXPECT_PGO=$EXPECT_PGO but no llvm-profdata next to $CXX; the readable-profile checks cannot run" >&2
            fail=1
        else
            echo "SKIP: no llvm-profdata next to $CXX; readable-profile checks not run"
        fi
    elif ! {
        printf 'int main(){return 0;}\n' > "$stub_dir/p.cpp" \
            && "$CXX" -fprofile-generate -o "$stub_dir/p" "$stub_dir/p.cpp" \
            && LLVM_PROFILE_FILE="$stub_dir/p.profraw" "$stub_dir/p" \
            && "$pd" merge -o "$good/$arch.profdata" "$stub_dir/p.profraw"
    } > "$stub_dir/setup.log" 2>&1; then
        echo "FAIL: readable profile: could not build, run and merge an instrumented program with $CXX and $pd" >&2
        cat "$stub_dir/setup.log" >&2
        fail=1
    else
        # An independent oracle for the id: it must mirror the Makefile's
        # BWA_PGO_ID (<arch>- and the first 12 hex digits of the sha256).
        sha=$({ sha256sum "$good/$arch.profdata" 2> /dev/null || shasum -a 256 "$good/$arch.profdata"; } | cut -c1-12)
        resolve BWA_PGO_MODE BWA_PGO_ID PGO_CXXFLAGS PGO_ID -- "${real[@]}" "PGO_DIR=$good"
        read_got < <(tail -n 4 "$out_file")
        if ((rc != 0)) || [[ ${got[0]:-} != on || ${got[1]:-} != "$arch-$sha" ]] \
            || [[ ${got[2]:-} != *"-fprofile-use=$good/$arch.profdata"* || ${got[2]:-} != *-Wno-backend-plugin* ]] \
            || [[ ${got[3]:-} != "$arch-$sha" ]]; then
            echo "FAIL: readable profile: expected on, $arch-$sha, -fprofile-use on it and the banner id; got ${got[*]:-} (exit $rc)" >&2
            cat "$err_file" >&2
            fail=1
        else
            echo "ok: readable profile -> on ($arch-$sha)"
        fi
        resolve PGO_CXXFLAGS -- "${real[@]}" "PGO_DIR=$good" PGO_WARN=1
        warn_flags=$(tail -n 1 "$out_file")
        if [[ $warn_flags == *-Wno-backend-plugin* ]] || [[ $warn_flags != *"-no-pgo-warn-mismatch-comdat-weak=false"* ]] \
            || [[ $warn_flags != *-pgo-warn-missing-function* ]]; then
            echo "FAIL: PGO_WARN=1: expected the mismatch warnings on, COMDAT ones and missing functions included; got '$warn_flags'" >&2
            fail=1
        else
            echo "ok: PGO_WARN=1 shows the profile-mismatch warnings, COMDAT functions and missing functions included"
        fi
        expect_mode off "BWA_PGO_MODE=off on the command line" "${real[@]}" "PGO_DIR=$good" BWA_PGO_MODE=off
        # PGO=off is the opt-out: with a profile this clang can read, it must
        # still resolve off, without a NOTE.
        expect_mode off "PGO=off with a readable profile" "${real[@]}" "PGO_DIR=$good" PGO=off
        expect_note no "PGO=off with a readable profile"
    fi

    # The committed profile resolves auto to on (EXPECT_PGO, when set), from
    # the stand-in checkout whose path has a space: PGO_DIR is relative, so no
    # path is split.
    if [[ -e pgo/$arch.profdata ]]; then
        want=${EXPECT_PGO:-on}
        rc=0
        "$MAKE" -C "$sp" -s print-BWA_PGO_MODE ARM_TUNE= CXX="$CXX" CC="$CC" LTO=off > "$out_file" 2> "$err_file" || rc=$?
        if ((rc != 0)) || [[ "$(tail -n 1 "$out_file")" != "$want" ]]; then
            echo "FAIL: committed profile, PGO=auto, from a checkout path with a space: expected $want, got '$(tail -n 1 "$out_file")' (exit $rc)" >&2
            cat "$err_file" >&2
            fail=1
        else
            echo "ok: committed profile, PGO=auto, from a checkout path with a space -> $want"
        fi
    elif [[ -n ${EXPECT_PGO:-} ]]; then
        echo "FAIL: EXPECT_PGO=$EXPECT_PGO but there is no committed pgo/$arch.profdata" >&2
        fail=1
    else
        echo "SKIP: committed profile: no pgo/$arch.profdata"
    fi
fi

if ((fail)); then
    echo "FAIL: make_pgo_mode (see the FAIL lines above)" >&2
    exit 1
fi
echo "PASS: make_pgo_mode (PGO= resolution, NOTE/stdout contract, PGO id, sub-makes, compile lines, pgo-merge, pgo-check, pgo-clean)"
