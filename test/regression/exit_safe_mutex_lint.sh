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
# through each file, preprocessor lines skipped; in a file where an #if leaves
# them unbalanced, a declaration that starts in column 0 counts as namespace
# scope too. A name followed by a parameter list (`make_mutex();`,
# `make_mutex(std::size_t);`) declares a function and is not flagged, unless a
# later declarator shares its type (`make_mutex(), held;`), but one followed by
# an initializer (`locks(8)`, `locks(int(8))`) is an object; a parameter, even
# of a `static` function, is not. `alignas(...)` may lead a namespace-scope
# one, and `const` or `volatile` may follow the type.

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
    echo "FAIL: no C/C++ sources under $scan_root/ -- nothing was linted" >&2
    exit 1
fi

# A declaration: the type, bare or inside the owning wrappers, then (no `&` or
# `*`) a name and one of `;`, `,`, `{`, `(`, `=` or `[`, where a `(` that opens
# a parameter list makes it a function, which is skipped. Flagged when its
# statement has `static` or `thread_local` as a whole word before the type, or
# has only `inline`, `extern`, `const`, `constinit` or `alignas(...)` there and
# sits at namespace scope. When the type is followed by `*` or `&` instead, the
# same test applies if a later declarator of the statement (after a `,` outside
# parentheses, brackets, braces and template argument lists, a `<` that no `>`
# closes being a comparison) starts with a name rather than `*` or `&`, and the
# type is not a template argument or a parameter. Word boundaries are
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
            } else underflow = 1
            pending = 0
        } else if (c == ";" || c == "(" || c == "=") {
            pending = 0
        } else if (c ~ /[A-Za-z_]/ && (i == 1 || substr(s, i - 1, 1) !~ /[A-Za-z0-9_]/)) {
            rest = substr(s, i)
            if (rest ~ /^namespace([^A-Za-z0-9_]|$)/ || rest ~ /^extern[ \t]*"[ \t]*"/) pending = 1
        }
    }
}
# Where the template argument list that the `<` at s[i] would open closes: the
# index of its matching `>`, or 0 when no list closes there, so the `<` is a
# comparison. The `<` must follow a name with no space and not be `<<` or `<=`;
# the list may hold nested lists, parentheses and commas, but it ends unclosed
# (0) at a `;`, `?`, `{`, `}`, a lone `:`, `&&`, `||` or a `)` or `]` it did not
# open, none of which a template argument list holds at its own level
# (`flag<1 ? a : b, m` is a comparison; `make<int, long>()` is a list).
function tmpl_close(s, i,    n, c, d, depth, nest) {
    n = length(s)
    if (i == 1 || substr(s, i - 1, 1) !~ /[A-Za-z0-9_]/ || substr(s, i + 1, 1) ~ /[<=]/) return 0
    depth = 0
    nest = 0
    for (; i <= n; i++) {
        c = substr(s, i, 1)
        d = substr(s, i, 2)
        if (c == "(" || c == "[") nest++
        else if (c == ")" || c == "]") { if (--nest < 0) return 0 }
        else if (nest > 0) continue
        else if (c == "<" && substr(s, i - 1, 1) ~ /[A-Za-z0-9_]/ && substr(s, i + 1, 1) !~ /[<=]/) depth++
        else if (c == ">" && substr(s, i - 1, 1) != "-") { if (--depth == 0) return i }
        else if (c == ";" || c == "?" || c == "{" || c == "}" || d == "&&" || d == "||") return 0
        else if (c == ":") { if (substr(s, i + 1, 1) == ":") i++; else return 0 }
    }
    return 0
}
# Whether s, the rest of a line after the leading `*` or `&` declarator of a
# declaration, holds a later declarator by value: a `,` outside parentheses,
# brackets, braces and template argument lists (tmpl_close), followed by a
# name, before the statement ends.
function later_by_value(s,    i, n, c, nest, j, k) {
    n = length(s)
    nest = 0
    for (i = 1; i <= n; i++) {
        c = substr(s, i, 1)
        if (c == "(" || c == "[" || c == "{") nest++
        else if (c == ")" || c == "]" || c == "}") { if (--nest < 0) return 0 }
        else if (c == "<" && (k = tmpl_close(s, i)) > 0) i = k
        else if (c == ";" && nest == 0) return 0
        else if (c == "," && nest == 0) {
            for (j = i + 1; j <= n && substr(s, j, 1) ~ /[ \t]/; j++) ;
            if (substr(s, j, 1) ~ /[A-Za-z_]/) return 1
        }
    }
    return 0
}
# Where the parameter list whose `(` comes just before s closes: the index in s
# of its matching `)`, or 0 when it does not close on the line.
function params_end(s,    i, n, c, nest) {
    n = length(s)
    nest = 1
    for (i = 1; i <= n; i++) {
        c = substr(s, i, 1)
        if (c == "(") nest++
        else if (c == ")" && --nest == 0) return i
    }
    return 0
}
# Whether s, the rest of a line after the `name(` of a declaration, opens a
# parameter list rather than an initializer: `)` (an empty list, which C++
# reads as a function too), `void)`, a type keyword not followed by `(` (so
# `locks(int(8))`, a conversion, is an initializer; `int (*fp)(int)`, with a
# `*` or `&` inside, is a parameter), a type then a name (`int n`, `Foo *p`,
# `std::string &s`), an unnamed one (`Foo *`, `std::string &`) or an unnamed
# `std::` type (`std::size_t`). An initializer of names multiplied
# (`locks(a * b)`) reads as a parameter here, as it can in C++, and so does a
# lone `std::` constant (`locks(std::nothrow)`).
function opens_params(s,    kw) {
    kw = "(const|volatile|unsigned|signed|struct|enum|class|typename|bool|char|short|int|long|float|double|auto)"
    return s ~ /^[ \t]*(void[ \t]*)?\)/ ||
        s ~ ("^[ \t]*" kw "([^A-Za-z0-9_( \t]|[ \t]+[^( \t]|[ \t]*$)") ||
        s ~ ("^[ \t]*" kw "[ \t]*\\([ \t]*[*&]") ||
        s ~ /^[ \t]*[A-Za-z_][A-Za-z0-9_:]*(<[^()]*>)?([ \t]+|[ \t]*[*&]+[ \t]*)[A-Za-z_][A-Za-z0-9_]*[ \t]*([,)=[]|$)/ ||
        s ~ /^[ \t]*[A-Za-z_][A-Za-z0-9_:]*(<[^()]*>)?[ \t]*[*&]+[ \t]*[,)]/ ||
        s ~ /^[ \t]*std::[A-Za-z_][A-Za-z0-9_:]*(<[^()]*>)?[ \t]*[,)]/
}
# Two passes over each file (the script names it twice). The first only follows
# the braces, to learn whether an #if leaves them unbalanced (open at the end,
# or closed past depth 0); only then does the second take a declaration in
# column 0 for namespace scope whatever the braces say.
FNR == 1 {
    pass++
    if (pass == 2) unbalanced = depth != 0 || underflow
    depth = 0; others = 0; pending = 0; in_block = 0; underflow = 0
}
pass == 1 {
    line = strip($0)
    if (line !~ /^[ \t]*#/) braces(line)
    next
}
BEGIN {
    type = "std::(mutex|recursive_mutex|timed_mutex|recursive_timed_mutex|shared_mutex|shared_timed_mutex|condition_variable|condition_variable_any)"
    wrap = "std::(unique_ptr|shared_ptr|vector|array|deque|optional)[ \t]*<[ \t]*"
    owned = "(" wrap ")+" type "([ \t]*(,[^<>;]*)?>)+[ \t]*"
    # cv qualifiers may follow the type: `std::mutex const g_m;`.
    decl = "(" owned "|" type "[ \t]+)((const|volatile)[ \t]+)*[A-Za-z_][A-Za-z0-9_]*[ \t]*[;,{(=[]"
    ptr = "(" owned "|" type "[ \t]*)((const|volatile)[ \t]*)*[*&]"
    # What may come before the type of a namespace-scope declaration with no
    # `static` or `thread_local`: in a statement, and in column 0.
    lead = "((inline|extern|const|constinit)[ \t]+|alignas[ \t]*\\([^()]*\\)[ \t]*)*"
    stmt_lead = "^[ \t]*" lead "$"
    head_lead = "^" lead "$"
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
        # A name followed by a parameter list declares a function, no object,
        # unless a later declarator after the list shares the type
        # (`std::unique_ptr<std::mutex> make_mutex(), held;`).
        if (substr(rest, pos + len - 1, 1) == "(" && opens_params(substr(rest, pos + len))) {
            pe = params_end(substr(rest, pos + len))
            if (pe == 0 || !later_by_value(substr(rest, pos + len + pe))) {
                braces(substr(rest, pos, len))
                off += pos + len - 1
                rest = substr(rest, pos + len)
                continue
            }
        }
        # Inside a parameter list (more `(` than `)` before it in the
        # statement), the match is a parameter, with automatic storage even
        # when the function is `static`.
        parens = stmt
        if (gsub(/\(/, "", parens) != gsub(/\)/, "", parens)) {
            braces(substr(rest, pos, len))
            off += pos + len - 1
            rest = substr(rest, pos + len)
            continue
        }
        # A leading pointer or reference counts only for a by-value declarator
        # after it, and only outside a template argument list.
        if (substr(rest, pos + len - 1, 1) ~ /[*&]/) {
            angles = stmt
            if (gsub(/</, "", angles) != gsub(/>/, "", angles) ||
                !later_by_value(substr(rest, pos + len))) {
                braces(substr(rest, pos, len))
                off += pos + len - 1
                rest = substr(rest, pos + len)
                continue
            }
        }
        if (stmt ~ /(^|[^A-Za-z0-9_])(static|thread_local)([^A-Za-z0-9_]|$)/ ||
            stmt ~ stmt_lead && (others == 0 || unbalanced && head ~ head_lead)) {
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
    if ! file_hits="$(mawk "$scan_file" "$file" "$file")"; then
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
