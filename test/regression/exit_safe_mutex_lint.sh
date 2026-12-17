#!/bin/bash
# Reject a std::mutex or std::condition_variable (and their recursive, timed and
# shared kin) with static or thread storage duration in src/, held by value or
# by an owning wrapper (std::unique_ptr, shared_ptr, vector, array, deque or
# optional of one): a `static` or `thread_local` one at any scope, or one
# declared at namespace scope, in a named, anonymous or `extern "C"` block,
# indented or not, or on the line that opens it.
#
# Such an object has a destructor, which exit() runs, as a static destructor,
# while other threads may still be running. mem's workers lock several of these
# mutexes as they align; an exit() raised beside them (before #991, a malformed
# record in a later batch) destroyed the mutex under a worker, and libc++
# (macOS) aborted the run on the next lock with `mutex lock failed: Invalid
# argument`, exit 134 instead of 1. GCC's library has a no-op mutex destructor,
# so no Linux run shows the bug, and this lint is the check that does. The
# idiom that is safe here is one that is never destroyed, built on first use:
#
#     static std::mutex &g_mtx() { static std::mutex *m = new std::mutex; return *m; }
#
# or a pthread_mutex_t with PTHREAD_MUTEX_INITIALIZER, which has no destructor.
# A `thread_local` one is flagged like a `static` one, though exit() destroys
# only the calling thread's copy: another thread can reach that copy only
# through a pointer, and nothing in src/ needs one. A local (non-static) one and
# a non-static member are not flagged. A declaration that opens with a pointer
# or reference (`static std::mutex *p = nullptr, m;`) is flagged when a later
# declarator is held by value. A member of a by-value static object, a wrapper
# this list does not name, and a declaration split across lines are not caught.
#
# The match is per physical line, with comments and the contents of string and
# character literals blanked, and needs the `std::` qualifier (no source here
# writes `using namespace std` for these). Scope comes from following the braces
# through each file, preprocessor lines skipped; a declaration that starts in
# column 0 counts as namespace scope too, should an #if leave them unbalanced.

set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$repo_root"

if (($# > 1)); then
    echo "usage: ${BASH_SOURCE[0]##*/} [directory-to-scan]" >&2
    exit 2
fi

# The directory to scan, src/ by default; the argument lets
# exit_safe_mutex_lint_selftest.sh aim the same matcher at fixture trees.
scan_root="${1:-src}"

if [[ ! -d $scan_root ]]; then
    echo "FAIL: no $scan_root/ directory under $repo_root -- nothing was linted" >&2
    exit 1
fi

sources=()
while IFS= read -r -d '' file; do
    sources+=("$file")
done < <(find "$scan_root" -type f \( \
    -name '*.c' -o -name '*.cc' -o -name '*.cpp' -o -name '*.cxx' -o \
    -name '*.h' -o -name '*.hh' -o -name '*.hpp' -o -name '*.hxx' -o \
    -name '*.inc' -o -name '*.ipp' -o -name '*.tcc' \) -print0)

if ((${#sources[@]} == 0)); then
    echo "FAIL: no C/C++ sources under $scan_root/ -- nothing was linted" >&2
    exit 1
fi

# A declaration: the type, bare or inside the owning wrappers, then (no `&` or
# `*`) a name and one of `;`, `,`, `{`, `(`, `=` or `[`. Flagged when its
# statement has `static` or `thread_local` as a whole word before the type, or
# has only `inline`, `extern`, `const` or `constinit` there and sits at
# namespace scope. When the type is followed by `*` or `&` instead, the same
# test applies if a later declarator of the statement (after a `,` outside
# parentheses, brackets and braces) starts with a name rather than `*` or `&`,
# and the type is not a template argument or a parameter. Word boundaries are
# explicit character classes, not the GNU-only `\b`.
# shellcheck disable=SC2016  # $0 is awk's
scan_file='
# Blank comments and the contents of string and character literals, keeping
# every other character in place; in_block carries a /* comment across lines.
function strip(s,    out, i, n, c, d, q) {
    out = ""
    n = length(s)
    i = 1
    while (i <= n) {
        c = substr(s, i, 1)
        d = substr(s, i, 2)
        if (in_block) {
            if (d == "*/") { in_block = 0; out = out "  "; i += 2 } else { out = out " "; i++ }
            continue
        }
        if (d == "/*") { in_block = 1; out = out "  "; i += 2; continue }
        if (d == "//") break
        if (c == "\"" || c == "\047") {
            q = c
            out = out q
            i++
            while (i <= n) {
                c = substr(s, i, 1)
                if (c == "\\") { out = out "  "; i += 2; continue }
                if (c == q) break
                out = out " "
                i++
            }
            out = out q
            i++
            continue
        }
        out = out c
        i++
    }
    return out
}
# Follow the braces of s: a brace opened after `namespace` or `extern "C"`
# keeps namespace scope, any other (a class, function or initializer) leaves it.
function braces(s,    i, n, c, rest) {
    n = length(s)
    for (i = 1; i <= n; i++) {
        c = substr(s, i, 1)
        if (c == "{") {
            depth++
            kind[depth] = pending ? "n" : "o"
            if (!pending) others++
            pending = 0
        } else if (c == "}") {
            if (depth > 0) {
                if (kind[depth] == "o") others--
                depth--
            }
            pending = 0
        } else if (c == ";" || c == "(" || c == "=") {
            pending = 0
        } else if (c ~ /[A-Za-z_]/ && (i == 1 || substr(s, i - 1, 1) !~ /[A-Za-z0-9_]/)) {
            rest = substr(s, i)
            if (rest ~ /^namespace([^A-Za-z0-9_]|$)/ || rest ~ /^extern[ \t]*"[ \t]*"/) pending = 1
        }
    }
}
# Whether s, the rest of a line after the leading `*` or `&` declarator of a
# declaration, holds a later declarator by value: a `,` outside parentheses,
# brackets and braces, followed by a name, before the statement ends.
function later_by_value(s,    i, n, c, nest, j) {
    n = length(s)
    nest = 0
    for (i = 1; i <= n; i++) {
        c = substr(s, i, 1)
        if (c == "(" || c == "[" || c == "{") nest++
        else if (c == ")" || c == "]" || c == "}") { if (--nest < 0) return 0 }
        else if (c == ";" && nest == 0) return 0
        else if (c == "," && nest == 0) {
            for (j = i + 1; j <= n && substr(s, j, 1) ~ /[ \t]/; j++) ;
            if (substr(s, j, 1) ~ /[A-Za-z_]/) return 1
        }
    }
    return 0
}
FNR == 1 { depth = 0; others = 0; pending = 0; in_block = 0 }
BEGIN {
    type = "std::(mutex|recursive_mutex|timed_mutex|recursive_timed_mutex|shared_mutex|shared_timed_mutex|condition_variable|condition_variable_any)"
    wrap = "std::(unique_ptr|shared_ptr|vector|array|deque|optional)[ \t]*<[ \t]*"
    owned = "(" wrap ")+" type "([ \t]*(,[^<>;]*)?>)+[ \t]*"
    decl = "(" owned "|" type "[ \t]+)[A-Za-z_][A-Za-z0-9_]*[ \t]*[;,{(=[]"
    ptr = "(" owned "|" type "[ \t]*)[*&]"
}
# Every declaration on the line is checked, each with the scope the braces
# before it leave; the line is printed once.
{
    line = strip($0)
    if (line ~ /^[ \t]*#/) next
    rest = line
    off = 0
    while (match(rest, decl "|" ptr)) {
        pos = RSTART
        len = RLENGTH
        braces(substr(rest, 1, pos - 1))
        head = substr(line, 1, off + pos - 1)
        # The statement the declaration is in: what follows the last brace or `;`.
        stmt = head
        sub(/^.*[{};]/, "", stmt)
        # A leading pointer or reference counts only for a by-value declarator
        # after it, and only outside a template argument or parameter list.
        if (substr(rest, pos + len - 1, 1) ~ /[*&]/) {
            angles = stmt
            parens = stmt
            if (gsub(/</, "", angles) != gsub(/>/, "", angles) ||
                gsub(/\(/, "", parens) != gsub(/\)/, "", parens) ||
                !later_by_value(substr(rest, pos + len))) {
                braces(substr(rest, pos, len))
                off += pos + len - 1
                rest = substr(rest, pos + len)
                continue
            }
        }
        if (stmt ~ /(^|[^A-Za-z0-9_])(static|thread_local)([^A-Za-z0-9_]|$)/ ||
            stmt ~ /^[ \t]*((inline|extern|const|constinit)[ \t]+)*$/ && (others == 0 || head ~ /^((inline|extern|const|constinit)[ \t]+)*$/)) {
            printf "%s:%d:%s\n", FILENAME, FNR, $0
            rest = substr(rest, pos)
            break
        }
        braces(substr(rest, pos, len))
        off += pos + len - 1
        rest = substr(rest, pos + len)
    }
    braces(rest)
}
'

hits=""
for file in "${sources[@]}"; do
    if ! file_hits="$(mawk "$scan_file" "$file")"; then
        echo "FAIL: unable to scan $file -- lint did not complete" >&2
        exit 1
    fi
    if [[ -n $file_hits ]]; then
        hits+="$file_hits"$'\n'
    fi
done

if [[ -n $hits ]]; then
    echo "FAIL: mutex or condition variable with static or thread storage held by value or an owning wrapper in $scan_root/:" >&2
    echo >&2
    printf '%s' "$hits" >&2
    echo >&2
    echo "exit() destroys it while other threads may still lock it (libc++ then" >&2
    echo "aborts the run). Make it never destroyed, built on first use:" >&2
    echo "    static std::mutex &g_mtx() { static std::mutex *m = new std::mutex; return *m; }" >&2
    exit 1
fi

echo "PASS: exit_safe_mutex_lint (no static mutex or condition variable held by value or an owning wrapper in $scan_root/)"
