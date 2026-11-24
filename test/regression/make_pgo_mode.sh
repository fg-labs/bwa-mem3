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
#     without a NOTE, while PGO=on goes on to look for the profile.
#   - With a real LLVM clang (not macOS): a profile directory without this
#     arch's profile, or with an unreadable one, resolves auto to off with a
#     NOTE on stderr only, and fails PGO=on; a readable profile resolves auto
#     to on, with -fprofile-use on that file, -Wno-backend-plugin unless
#     PGO_WARN=1, and BWA_PGO_ID = <arch>-<sha256 prefix>.
#   - BWA_PGO_MODE=off on the command line (what pgo-generate / pgo-use pass
#     their inner make) wins over a resolved on.
#   - pgo-generate / pgo-use dry runs pass BWA_PGO_MODE=off, and on x86 build the
#     multi-tier binary (all-single); all-single builds mimalloc when it links it;
#     pgo-use with clang merges with llvm-profdata and passes no
#     -fprofile-correction.
#   - PGO_EXCLUDE (default src/fm_index_writer.cpp) compiles those TUs without
#     -fprofile-use and the rest with it; PGO_EXCLUDE= profiles every TU.
#   - With EXPECT_PGO set (CI's clang rows set it to `on`), the committed profile
#     must resolve auto to that mode; it fails when the real-toolchain checks
#     cannot run (not LLVM clang on Linux).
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
        for a in "$@"; do
            case "$a" in --target=*) t=${a#--target=} ;; esac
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
    || ! grep -qF -- "-fprofile-generate=$PWD/pgo_profiles" <<< "$gen_out"; then
    echo "FAIL: pgo-generate: expected it to remove pgo_profiles/*.profraw and default.profdata and pass -fprofile-generate=$PWD/pgo_profiles" >&2
    echo "$gen_out" >&2
    fail=1
else
    echo "ok: pgo-generate clears the old raw profiles and writes them by absolute path"
fi
# all-single (pgo-generate / pgo-use's x86 goal, which `single` also reaches)
# links mimalloc, so it must build it on a tree that has not built it yet.
# ZLIBNG_USE_VENDORED=0: on an unbuilt tree the vendored zlib-ng's `cd build &&
# cmake` line (it holds $(MAKE), so it runs under -n) would fail first.
mi_out=$("$MAKE" -n all-single "CXX=$CXX" "CC=$CC" LTO=off PGO=off USE_MIMALLOC=1 ZLIBNG_USE_VENDORED=0 \
    "MIMALLOC_BUILD=$stub_dir/nomimalloc" 'MAKE=echo SUBMAKE' 2>&1) || true
if ! grep -qF -- "mkdir -p $stub_dir/nomimalloc" <<< "$mi_out"; then
    echo "FAIL: all-single does not build mimalloc before linking it" >&2
    fail=1
else
    echo "ok: all-single builds mimalloc before linking it"
fi
# PGO_EXCLUDE: the index writer is compiled without the profile by default, the
# rest with it; PGO_EXCLUDE= profiles it too. BWA_PGO_MODE=on on the command line
# skips the toolchain resolution, so this dry run needs no real profile.
pgo_on=(LTO=off BWA_PGO_MODE=on BWA_PGO_PROFILE=/nonexistent/p.profdata BWA_PGO_ID=t-0)
excl_line() { grep -E -- " $2( |$)" <<< "$("$MAKE" -n -B "${2%.cpp}.o" "${pgo_on[@]}" "${@:3}" 2>&1)" | tail -n 1 | grep -c -- "-fprofile-use=$1" || true; }
if [[ $(excl_line /nonexistent/p.profdata src/fm_index_writer.cpp) != 0 ]] \
    || [[ $(excl_line /nonexistent/p.profdata src/bwamem.cpp) != 1 ]] \
    || [[ $(excl_line /nonexistent/p.profdata src/fm_index_writer.cpp PGO_EXCLUDE=) != 1 ]]; then
    echo "FAIL: PGO_EXCLUDE: expected src/fm_index_writer.cpp without -fprofile-use by default, with it under PGO_EXCLUDE=, and src/bwamem.cpp with it" >&2
    fail=1
else
    echo "ok: PGO_EXCLUDE keeps the profile off src/fm_index_writer.cpp by default"
fi
if "$CXX" --version 2> /dev/null | head -1 | grep -q clang; then
    out=$("$MAKE" -n pgo-use "CXX=$CXX" "CC=$CC" LTO=off 'MAKE=echo SUBMAKE' 2>&1) || true
    if grep -qF -- '-fprofile-correction' <<< "$out" || ! grep -qF -- '-fprofile-use=pgo_profiles/default.profdata' <<< "$out"; then
        echo "FAIL: pgo-use with clang: expected -fprofile-use=<dir>/default.profdata and no -fprofile-correction" >&2
        echo "$out" >&2
        fail=1
    else
        echo "ok: pgo-use with clang passes no -fprofile-correction"
    fi
    # pgo-merge (pgo-use's first step), run for real against a stub
    # llvm-profdata that records its arguments: it must merge every raw
    # profile into <dir>/default.profdata.
    mdir="$stub_dir/merge"
    mkdir -p "$mdir/prof"
    : > "$mdir/prof/a.profraw"
    : > "$mdir/prof/b.profraw"
    cat > "$mdir/llvm-profdata" << EOF
#!/bin/sh
echo "\$*" > "$mdir/args"
EOF
    chmod +x "$mdir/llvm-profdata"
    rc=0
    "$MAKE" -s pgo-merge "CXX=$CXX" "CC=$CC" LTO=off "LLVM_PROFDATA=$mdir/llvm-profdata" \
        "PGO_PROFILE_DIR=$mdir/prof" > "$out_file" 2> "$err_file" || rc=$?
    want="merge -o $mdir/prof/default.profdata $mdir/prof/a.profraw $mdir/prof/b.profraw"
    if ((rc != 0)) || [[ "$(cat "$mdir/args" 2> /dev/null)" != "$want" ]]; then
        echo "FAIL: pgo-merge: expected llvm-profdata '$want', got '$(cat "$mdir/args" 2> /dev/null)' (exit $rc)" >&2
        cat "$err_file" >&2
        fail=1
    else
        echo "ok: pgo-merge merges the raw profiles with llvm-profdata"
    fi
fi

# make pgo-check: the gate itself, on canned logs (PGO_CHECK_LOG skips the
# build), and its refusals. Stub gcc args, so nothing here needs a real profile.
logs="$stub_dir/logs"
mkdir -p "$logs"
printf 'clean build\n' > "$logs/clean"
{
    echo "warning: src/a.cpp: function control flow change detected (hash mismatch) _Z1fi Hash = 1 [-Wbackend-plugin]"
    echo "warning: src/b.cpp: function control flow change detected (hash mismatch) _Z1gi Hash = 2 [-Wbackend-plugin]"
    echo "warning: src/c.cpp: function control flow change detected (hash mismatch) _Z1fi Hash = 1 [-Wbackend-plugin]"
    echo "warning: src/d.cpp: no profile data available for function _Z5newfni Hash = 3 [-Wbackend-plugin]"
} > "$logs/stale2"
# expect_check <pass|fail> <output substring> <description> <make args...>
expect_check() {
    local want=$1 msg=$2 what=$3 bad=0
    shift 3
    rc=0
    "$MAKE" -s pgo-check ARM_TUNE= "${gcc_args[@]}" "$@" > "$out_file" 2> "$err_file" || rc=$?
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
expect_check fail "PGO resolves to off" "PGO resolving off (gcc)"
expect_check fail "must be a non-negative integer" "PGO_STALE_MAX=none" "PGO_CHECK_LOG=$logs/clean" PGO_STALE_MAX=none
expect_check fail "must be a non-negative integer" "PGO_STALE_MAX empty" "PGO_CHECK_LOG=$logs/clean" PGO_STALE_MAX=
expect_check pass "0 function(s) with a stale profile" "no stale function" "PGO_CHECK_LOG=$logs/clean"
expect_check fail "2 function(s) with a stale profile" "two stale functions" "PGO_CHECK_LOG=$logs/stale2"
expect_check pass "1 function(s) with no profile" "two stale functions, PGO_STALE_MAX=2" "PGO_CHECK_LOG=$logs/stale2" PGO_STALE_MAX=2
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

# pgo-clean removes PGO_PROFILE_DIR with rm -rf: it must refuse the committed
# profiles' directory (checked for real, on stand-in directories) and say the
# other unsafe values are unsafe (checked without running it).
cdir="$stub_dir/committed"
mkdir -p "$cdir"
: > "$cdir/keep.profdata"
rc=0
"$MAKE" -s pgo-clean "PGO_DIR=$cdir" "PGO_PROFILE_DIR=$cdir" > "$out_file" 2> "$err_file" || rc=$?
if ((rc == 0)) || [[ ! -e $cdir/keep.profdata ]] || ! grep -qF "refusing" "$err_file"; then
    echo "FAIL: pgo-clean with PGO_PROFILE_DIR=PGO_DIR: expected a refusal with the directory kept (exit $rc)" >&2
    cat "$err_file" >&2
    fail=1
else
    echo "ok: pgo-clean refuses PGO_PROFILE_DIR=PGO_DIR"
fi
for d in . pgo "$(dirname "$PWD")"; do
    resolve PGO_CLEAN_UNSAFE -- "${gcc_args[@]}" "PGO_PROFILE_DIR=$d"
    if [[ -z "$(tail -n 1 "$out_file")" ]]; then
        echo "FAIL: pgo-clean: PGO_PROFILE_DIR=$d is not flagged unsafe" >&2
        fail=1
    else
        echo "ok: pgo-clean flags PGO_PROFILE_DIR=$d unsafe"
    fi
done
resolve PGO_CLEAN_UNSAFE -- "${gcc_args[@]}"
if [[ -n "$(tail -n 1 "$out_file")" ]]; then
    echo "FAIL: pgo-clean: the default PGO_PROFILE_DIR is flagged unsafe" >&2
    fail=1
else
    echo "ok: pgo-clean accepts the default PGO_PROFILE_DIR"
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
    pd="$("$CXX" -print-prog-name=llvm-profdata)"
    command -v "$pd" > /dev/null 2>&1 || pd="llvm-profdata-$("$CXX" -dumpversion | cut -d. -f1)"
    if ! command -v "$pd" > /dev/null 2>&1; then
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
        sha=$({ sha256sum "$good/$arch.profdata" 2> /dev/null || shasum -a 256 "$good/$arch.profdata"; } | cut -c1-12)
        resolve BWA_PGO_MODE BWA_PGO_ID PGO_CXXFLAGS PGO_ID_CXXFLAGS -- "${real[@]}" "PGO_DIR=$good"
        mapfile -t got < <(tail -n 4 "$out_file")
        if ((rc != 0)) || [[ ${got[0]} != on || ${got[1]} != "$arch-$sha" ]] \
            || [[ ${got[2]} != *"-fprofile-use=$good/$arch.profdata"* || ${got[2]} != *-Wno-backend-plugin* ]] \
            || [[ ${got[3]} != *"-DBWA3_PGO_ID="*"$arch-$sha"* ]]; then
            echo "FAIL: readable profile: expected on, $arch-$sha, -fprofile-use on it and -DBWA3_PGO_ID; got ${got[*]} (exit $rc)" >&2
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

    if [[ -n ${EXPECT_PGO:-} ]]; then
        expect_mode "$EXPECT_PGO" "committed profile, PGO=auto" CXX="$CXX" CC="$CC"
    fi
    # The committed profile resolves from a checkout path with a space in it:
    # PGO_DIR is relative, so no path is split. The stand-in checkout is a real
    # directory (make's CURDIR resolves symlinks) of links to the tree's entries.
    if [[ -e pgo/$arch.profdata ]]; then
        sp="$stub_dir/sp ace"
        mkdir -p "$sp"
        for e in * .[!.]*; do
            [[ -e $e ]] && ln -s "$PWD/$e" "$sp/$e"
        done
        rc=0
        "$MAKE" -C "$sp" -s print-BWA_PGO_MODE ARM_TUNE= CXX="$CXX" CC="$CC" LTO=off > "$out_file" 2> "$err_file" || rc=$?
        if ((rc != 0)) || [[ "$(tail -n 1 "$out_file")" != on ]]; then
            echo "FAIL: checkout path with a space: expected on, got '$(tail -n 1 "$out_file")' (exit $rc)" >&2
            cat "$err_file" >&2
            fail=1
        else
            echo "ok: checkout path with a space -> on"
        fi
    fi
fi

if ((fail)); then
    echo "FAIL: make_pgo_mode (see the FAIL lines above)" >&2
    exit 1
fi
echo "PASS: make_pgo_mode (PGO= resolution, NOTE/stdout contract, sub-makes, compile lines, pgo-check, pgo-clean)"
