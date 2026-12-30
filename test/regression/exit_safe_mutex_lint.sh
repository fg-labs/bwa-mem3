#!/bin/bash
# Reject a std::mutex or std::condition_variable (and their recursive, timed and
# shared kin) held by value in src/, unless its line says that it is not static.
#
# A static one has a destructor, which exit() runs while other threads may still
# be running. mem's workers lock several mutexes as they align; an exit() raised
# beside them (before #991, a malformed record in a later batch) destroyed the
# mutex under a worker, and libc++ (macOS) aborted the run on the next lock with
# `mutex lock failed: Invalid argument`, exit 134 instead of 1. GCC's library
# has a no-op mutex destructor, so no Linux run shows the bug, and this lint is
# the check that does. The idiom that is safe is one that is never destroyed,
# built on first use:
#
#     static std::mutex &g_mtx() { static std::mutex *m = new std::mutex; return *m; }
#
# The lint does not work out storage from C++ source. It takes each line that
# names one of the types, comments aside, and accepts these uses of it: a
# pointer or reference to it, `new` of it, and a lock of it (`std::lock_guard<...>`
# and its kin). Any other use fails: a value, an owning wrapper, a factory such
# as std::make_unique, an alias. A local or a member is safe, and is accepted
# with `not static` in a comment on its line. A pointer or reference must end its
# declaration on its line, with no comma: `std::mutex *p, m;` declares a value
# too. Not caught: a type named without `std::`.

set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$repo_root"

if (($# > 1)); then
    echo "usage: ${BASH_SOURCE[0]##*/} [directory-to-scan]" >&2
    exit 2
fi

# The directory to scan, src/ by default; the argument lets
# exit_safe_mutex_lint_selftest.sh aim the same check at fixture trees.
scan_root="${1:-src}"

if [[ ! -d $scan_root ]]; then
    echo "FAIL: no $scan_root/ directory under $repo_root -- nothing was linted" >&2
    exit 1
fi

# The list goes through a file, not a process substitution, so a find that
# fails part-way (an unreadable subdirectory) fails the lint rather than
# leaving a partial list to PASS on.
source_list="$(mktemp)"
trap 'rm -f "$source_list"' EXIT
if ! find "$scan_root" -type f \( \
    -name '*.c' -o -name '*.cc' -o -name '*.cpp' -o -name '*.cxx' -o \
    -name '*.h' -o -name '*.hh' -o -name '*.hpp' -o -name '*.hxx' -o \
    -name '*.inc' -o -name '*.ipp' -o -name '*.tcc' \) -print0 > "$source_list"; then
    echo "FAIL: find could not list every source under $scan_root/ -- lint did not complete" >&2
    exit 1
fi
sources=()
while IFS= read -r -d '' file; do
    sources+=("$file")
done < "$source_list"

if ((${#sources[@]} == 0)); then
    echo "FAIL: no C or C++ sources under $scan_root/ -- nothing was linted" >&2
    exit 1
fi

# shellcheck disable=SC2016  # $0 is awk's
scan='
# The code of a line: comments and string and character literals blanked, so that
# a comment opener inside a literal opens nothing. in_block and in_raw follow a
# block comment and a raw string (in_raw is its closing delimiter) from line to
# line. Words are matched whole, so a digit separator opens no literal. A quote
# left over opens a literal this cannot follow, and sets unread.
function code(s,    out, tok, i) {
    out = ""
    while (s != "") {
        if (in_block || in_raw != "") {
            i = index(s, in_block ? "*/" : in_raw)
            if (!i) return out
            s = substr(s, i + (in_block ? 2 : length(in_raw)))
            in_block = 0
            in_raw = ""
            continue
        }
        if (!match(s, /[A-Za-z_][0-9A-Za-z_]*|[0-9][0-9A-Za-z_]*(\047[0-9A-Za-z_]+)*|"([^"\\]|\\.)*"|\047([^\047\\]|\\.)*\047|\/\/|\/\*|["\047]/))
            return out s
        tok = substr(s, RSTART, RLENGTH)
        out = out substr(s, 1, RSTART - 1)
        s = substr(s, RSTART + RLENGTH)
        if (tok == "//") return out
        if (tok == "/*") in_block = 1
        else if (tok ~ /^(u8|[uUL])?R$/ && s ~ /^"[^(]*\(/) {
            i = index(s, "(")
            in_raw = ")" substr(s, 2, i - 2) "\""
            s = substr(s, i + 1)
        } else if (tok ~ /^[0-9A-Za-z_]/) {
            out = out tok
            continue
        } else if (tok == "\"" || tok == "\047") {
            unread = 1
        }
        out = out " "
    }
    return out
}
# Whether a pointer or reference to the type is declared with something after it
# that may be a value: a comma, or a declaration that goes on to the next line. A
# parameter, inside parentheses, is not.
function more_declared(s,    before) {
    while (gsub(/\([^();]*\)|\{[^{};]*\}/, " ", s)) { }
    while (match(s, type cv "[*&]")) {
        before = substr(s, 1, RSTART - 1)
        s = substr(s, RSTART + RLENGTH)
        if (before !~ /\([^;{}]*$/ && s !~ /^[^,;{)>]*[;{)>]/) return 1
    }
    return 0
}
# A file that ends in a continued line leaves it held, not linted.
function unfinished() {
    if (held != "") printf "%s: ends in a backslash, cannot be linted\n", held_at
    held = ""
}
BEGIN {
    type = "std::(recursive_|timed_|recursive_timed_|shared_|shared_timed_)?mutex|std::condition_variable(_any)?"
    type = "(" type ")"
    cv = "([ \t]+(const|volatile))*[ \t]*"
}
END { unfinished() }
FNR == 1 { unfinished(); in_block = 0; in_raw = "" }
# A line that ends in a backslash is one with the next, as the compiler has it.
/\\$/ { held = held substr($0, 1, length($0) - 1); held_at = FILENAME ":" FNR; next }
{
    $0 = held $0
    held = ""
    unread = 0
    line = code($0)
    if (unread) printf "%s:%d: unclosed quote, cannot be linted: %s\n", FILENAME, FNR, $0
    if ($0 ~ /(\/\/|\/\*).*not static/) next
    gsub("std::(lock_guard|unique_lock|scoped_lock|shared_lock)[ \t]*<[ \t]*" type "[ \t]*>", " ", line)
    gsub("new([ \t]*[(][^()]*[)])?([ \t]+(const|volatile))*[ \t]*" type, " ", line)
    more = more_declared(line)
    gsub(type cv "[*&]", " ", line)
    if (more || line ~ type) printf "%s:%d:%s\n", FILENAME, FNR, $0
}
'

hits="$(awk "$scan" "${sources[@]}")" || {
    echo "FAIL: awk could not scan $scan_root/ -- lint did not complete" >&2
    exit 1
}

if [[ -n $hits ]]; then
    echo "FAIL: mutex or condition variable held by value in $scan_root/:" >&2
    printf '\n%s\n\n' "$hits" >&2
    echo "If it is static, exit() destroys it while other threads may still lock it" >&2
    echo "(libc++ then aborts the run). Make it never destroyed, built on first use:" >&2
    echo "    static std::mutex &g_mtx() { static std::mutex *m = new std::mutex; return *m; }" >&2
    echo "If it is a local or a member, end its line with \`// not static\`." >&2
    exit 1
fi

echo "PASS: exit_safe_mutex_lint (every mutex or condition variable held by value in $scan_root/ is marked not static)"
