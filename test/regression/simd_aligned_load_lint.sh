#!/usr/bin/env bash
# test/regression/simd_aligned_load_lint.sh
#
# Every array a SIMD kernel reads or writes with an aligned access must be
# declared with an alignment at least that of the access.
#
# The aligned load, store and stream intrinsics (_mm_load_si128,
# _mm256_store_si256, _mm512_load_si512, _mm512_load_epi32, _mm_load_ps, ...)
# and a dereference through a vector pointer (`*(__m256i *) a`) require an
# address aligned to the vector width (16, 32 or 64 bytes); on a misaligned one
# they fault (vmovdqa) or are undefined behaviour. A plain stack array
# `uint16_t a[N];` gets only its element alignment, so whether an access to it
# faults depends on the frame the compiler lays out: an optimized build usually
# happens to align it, and an -O0 build does not. The three 16-bit banded
# Smith-Waterman kernels declared `uint16_t tlen[SIMD_WIDTH16];` that way and
# loaded it aligned, which crashed a gcc -O0 (coverage) build of the unit tests
# with SIGSEGV; the arrays next to it (head, tail, qlen, myband) were already
# declared aligned(64).
#
# The check, per C/C++ source file under src/ (recursively), on the code with
# its // and /* */ comments removed:
#
#   - Declarations. A statement that starts with an integer or floating type
#     (int, short, long, char, float, double, [u]intN_t or size_t, the last two
#     with or without `std::`; after any static/const/... qualifiers and any
#     leading alignas(N) or __attribute__((aligned(N)))) records each of its
#     array declarators, so
#     `int16_t a[N] = {0}, b[N] __attribute((aligned(64)));` records both a and
#     b. A declarator's alignment is the largest N of an aligned(N) or alignas(N)
#     written before its initializer or before the type; an alignment that is not
#     a number (`aligned(SIMD_WIDTH8)`) cannot be evaluated here and is
#     accepted. Only an `aligned(` or `alignas(` token counts: the word in an
#     identifier or a comment does not.
#   - Accesses. The first argument of an aligned load, store or stream
#     intrinsic, and the operand of `*(__mNNNi *) x` or `((__mNNNi *) x)[i]`,
#     with or without a cast (`(T *)`, `(T const *)`, `reinterpret_cast<T *>(...)`),
#     in the forms `name`, `(name)`, `(name + off)` and `&name[i]`. When the
#     call or cast ends its line, the operand is read from the next non-blank
#     line.
#
# Each access to a recorded name must find, in the closest declaration of that
# name above it in the same function (a `}` in column 0 ends a function) that is
# still in scope, an alignment of at least the access width. A declaration
# inside a block is dropped when the block closes, and the one it shadowed
# applies again; braces inside string and character literals are not counted.
# Accesses through pointers, struct members and parameters are not checked:
# their alignment is set where the storage is allocated. A declaration is read
# from its first line: one that continues onto the next line is seen when that
# line ends inside its initializer, and its declarators after that line are
# not.
# simd_aligned_load_lint_selftest.sh aims the same matcher at a fixture tree, so
# a PASS here cannot come from a matcher that stopped matching.
#
# Usage: simd_aligned_load_lint.sh [directory-to-scan]   (default: src/)

set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
if (($# > 1)); then
    echo "usage: ${BASH_SOURCE[0]##*/} [directory-to-scan]" >&2
    exit 2
fi
scan_root="${1:-$repo_root/src}"

# Every way this lint can end up scanning nothing is a failure, not a PASS
# (see ndebug_gate_lint.sh): a lint that checks nothing reads as green.
if [[ ! -d $scan_root ]]; then
    echo "FAIL: simd_aligned_load_lint: '$scan_root' is not a directory -- nothing was linted"
    exit 1
fi

# The same extension list as ndebug_gate_lint.sh, recursively, so a kernel in a
# subdirectory or with another C/C++ extension does not fall outside the lint.
source_list="$(mktemp)"
trap 'rm -f "$source_list"' EXIT
# Process substitution would hide a producer failure after partial output.
# Finish the checked pipeline before consuming its NUL-delimited results.
if ! find "$scan_root" -type f \( \
    -name '*.c' -o -name '*.cc' -o -name '*.cpp' -o -name '*.cxx' -o \
    -name '*.h' -o -name '*.hh' -o -name '*.hpp' -o -name '*.hxx' -o \
    -name '*.inc' -o -name '*.ipp' -o -name '*.tcc' \) -print0 | sort -z > "$source_list"; then
    echo "FAIL: simd_aligned_load_lint: source discovery failed under '$scan_root'"
    exit 1
fi
sources=()
while IFS= read -r -d '' file; do
    sources+=("$file")
done < "$source_list"

if ((${#sources[@]} == 0)); then
    echo "FAIL: simd_aligned_load_lint: no C/C++ sources under '$scan_root' -- nothing was linted"
    exit 1
fi

# lint_file <file>: prints "<file>:<line>: ..." for every violation. al[name] is
# the alignment in bytes of the closest declaration of name above the access in
# the same function (0 when unaligned, -1 for an unchecked pointer binding; a
# symbolic alignment counts as 64), at[name]
# its line. Written for POSIX awk: no gawk extensions.
lint_file() {
    awk '
    # code(s): blank comments and literals without interpreting their contents
    # as code. Block comments and continued literals carry across lines.
    function code(s,    out, i, ch, next_ch, escaped) {
        out = ""
        escaped = 0
        for (i = 1; i <= length(s); i++) {
            ch = substr(s, i, 1)
            next_ch = substr(s, i + 1, 1)
            if (in_block) {
                if (ch == "*" && next_ch == "/") {
                    in_block = 0
                    i++
                }
                out = out " "
            } else if (in_quote != "") {
                out = out " "
                if (escaped) escaped = 0
                else if (ch == "\\") escaped = 1
                else if (ch == in_quote) in_quote = ""
            } else if (ch == "\047" && next_ch ~ /[A-Za-z_0-9]/ &&
                       substr(s, 1, i - 1) ~ /(^|[^A-Za-z_0-9\047])[0-9][A-Za-z_0-9\047]*$/) {
                # C++ digit separators belong to the number, not a literal.
                out = out ch
            } else if (ch == "\"" || ch == "\047") {
                in_quote = ch
                out = out " "
            } else if (ch == "/" && next_ch == "/") {
                break
            } else if (ch == "/" && next_ch == "*") {
                in_block = 1
                out = out " "
                i++
            } else {
                out = out ch
            }
        }
        return out
    }
    # alignment_of(t): the largest N of an aligned(N)/alignas(N) token in t, 64
    # for a symbolic one, -1 when t has none.
    function alignment_of(t,    best, a) {
        best = -1
        while (match(t, /(^|[^A-Za-z_0-9])(aligned|alignas)[ \t]*\(/)) {
            t = substr(t, RSTART + RLENGTH)
            if (match(t, /^[ \t]*\(?[ \t]*[0-9]+[ \t]*\)/)) {
                a = substr(t, RSTART, RLENGTH)
                gsub(/[^0-9]/, "", a)
                a += 0
            } else {
                a = 64
            }
            if (a > best) best = a
        }
        return best
    }
    # record(d, lead): record arrays and unchecked pointer bindings (-1), so
    # an inner pointer can shadow an array without inheriting its alignment.
    function record(d, lead,    name, pre, a, pointer, is_array) {
        pre = d
        sub(/^[ \t]*/, "", pre)
        pointer = (pre ~ /^\*/)
        while (match(pre, /^\*[ \t]*/) ||
               match(pre, /^(const|volatile|restrict|__restrict|__restrict__)[ \t]+/))
            pre = substr(pre, RLENGTH + 1)
        if (!match(pre, /^[A-Za-z_][A-Za-z_0-9]*/)) return
        name = substr(pre, 1, RLENGTH)
        is_array = (substr(pre, RLENGTH + 1) ~ /^[ \t]*\[/)
        if (!is_array && !pointer) return
        a = -1
        if (is_array) {
            pre = d
            sub(/=.*/, "", pre)
            a = alignment_of(pre)
            if (lead > a) a = lead
            if (a < 0) a = 0
        }
        # Save the binding this one shadows, restored when the block that
        # holds this declaration (at brace depth `depth`) closes.
        nrec++
        rec_name[nrec] = name
        rec_depth[nrec] = depth
        rec_has[nrec] = (name in al)
        if (rec_has[nrec]) {
            rec_al[nrec] = al[name]
            rec_at[nrec] = at[name]
        }
        al[name] = a
        at[name] = FNR
    }
    # close_to(d): a block closed and the brace depth fell to d; restore every
    # binding declared deeper than d to the one it shadowed.
    function close_to(d,    n) {
        while (nrec > 0 && rec_depth[nrec] > d) {
            n = rec_name[nrec]
            if (rec_has[nrec]) {
                al[n] = rec_al[nrec]
                at[n] = rec_at[nrec]
            } else {
                delete al[n]
                delete at[n]
            }
            nrec--
        }
    }
    # braces(s): sets depth_min and depth_end, the lowest brace depth reached
    # on s and the depth at its end, starting from depth. code() has already
    # blanked comments and literals, so their braces are not counted.
    function braces(s,    i, ch, d) {
        d = depth
        depth_min = d
        for (i = 1; i <= length(s); i++) {
            ch = substr(s, i, 1)
            if (ch == "{") d++
            else if (ch == "}" && --d < depth_min) depth_min = d
        }
        depth_end = d
    }
    function attr_len(s) {
        if (match(s, /^alignas[ \t]*\([^()]*\)[ \t]*/)) return RLENGTH
        if (match(s, /^__attribute(__)?[ \t]*\(\([^()]*(\([^()]*\))?[^()]*\)\)[ \t]*/)) return RLENGTH
        return 0
    }
    function declaration(s,    lead, n, i, c, depth, d, a) {
        sub(/^[ \t]+/, "", s)
        lead = -1
        while (1) {
            n = attr_len(s)
            if (n > 0) {
                a = alignment_of(substr(s, 1, n))
                if (a > lead) lead = a
                s = substr(s, n + 1)
                continue
            }
            if (match(s, /^(static|const|constexpr|volatile|register|thread_local|unsigned|signed)[ \t]+/)) {
                s = substr(s, RLENGTH + 1)
                continue
            }
            break
        }
        if (!match(s, /^((std::)?u?int(8|16|32|64)_t|int|short|long|char|float|double|(std::)?size_t)([ \t]+(int|long))*/)) return
        n = RLENGTH
        if (substr(s, n + 1, 1) !~ /[ \t*]/) return
        s = substr(s, n + 1)
        sub(/^[ \t]+/, "", s)
        while ((n = attr_len(s)) > 0) {
            a = alignment_of(substr(s, 1, n))
            if (a > lead) lead = a
            s = substr(s, n + 1)
        }
        # Split into declarators at the commas outside (), [] and {}. They are
        # recorded only once the statement is known to be a declaration: it
        # ends in a `;` on this line, or its line ends inside an initializer
        # (`= {` continued below). A line of a parameter list (`uint8_t a[],`
        # or `uint8_t a[])`) is neither, and a parameter is not checked.
        depth = 0
        d = ""
        nd = 0
        for (i = 1; i <= length(s); i++) {
            c = substr(s, i, 1)
            if (index("([{", c)) depth++
            else if (index(")]}", c)) depth--
            if (depth < 0) return
            if (depth == 0 && (c == "," || c == ";")) {
                decl[++nd] = d
                d = ""
                if (c == ";") break
                continue
            }
            d = d c
        }
        if (c != ";") {
            if (depth == 0) return
            decl[++nd] = d
        }
        for (i = 1; i <= nd; i++) record(decl[i], lead)
    }
    # operand(s): the array name an access operand s starts with, "" if none.
    function operand(s,    n) {
        while (1) {
            sub(/^[ \t]*/, "", s)
            if (match(s, /^\([ \t]*(const[ \t]+)?[A-Za-z_][A-Za-z_0-9]*([ \t]+const)?[ \t]*\*[ \t]*(const[ \t]*)?\)/) ||
                match(s, /^(reinterpret|static|const)_cast[ \t]*<[^>]*>[ \t]*\(/) ||
                match(s, /^\(/)) {
                s = substr(s, RLENGTH + 1)
                continue
            }
            break
        }
        sub(/^&[ \t]*/, "", s)
        if (!match(s, /^[A-Za-z_][A-Za-z_0-9]*/)) return ""
        n = substr(s, 1, RLENGTH)
        if (substr(s, RLENGTH + 1) ~ /^[ \t]*(\.|->)/) return ""
        return n
    }
    # pending(rest, w, is_sub): an access of width w whose operand would start
    # rest; when rest is blank the operand is on the next line, so carry the
    # width there (is_sub: it must be the `x)[i]` subscript form).
    function pending(rest, w, is_sub) {
        if (rest ~ /^[ \t]*$/) {
            pend_w = w
            pend_sub = is_sub
        }
    }
    function check(n, w) {
        if (n != "" && (n in al) && al[n] >= 0 && al[n] < w)
            printf "%s:%d: array %s, declared at line %d with alignment %d, is accessed with a %d-byte aligned SIMD load or store\n", FILENAME, FNR, n, at[n], al[n], w
    }
    {
        c = code($0)
        # A code-level `}` in column 0 ends a function. Do this after code()
        # so a closing brace in a comment cannot erase live bindings.
        if (c ~ /^}/) {
            split("", al); split("", at); nrec = 0; depth = 0; pend_w = 0
        }
        braces(c)
        # A line that opens with `}` closes its block before anything after
        # the brace; otherwise the line is read first and its blocks close
        # after it.
        lead_close = (c ~ /^[ \t]*}/)
        if (lead_close) close_to(depth_min)
        # An access whose operand is on the next non-blank line (a call or a
        # vector-pointer cast that ends its line).
        if (pend_w > 0 && c !~ /^[ \t]*$/) {
            if (!pend_sub || match(c, /^[ \t]*&?[ \t]*[A-Za-z_][A-Za-z_0-9]*[ \t]*\)[ \t]*\[/))
                check(operand(c), pend_w)
            pend_w = 0
        }
        declaration(c)
        rest = c
        while (match(rest, /_mm(256|512)?_(load|store|stream|stream_load)_(si(128|256|512)|epi(32|64)|ps|pd)[ \t]*\(/)) {
            call = substr(rest, RSTART, RLENGTH)
            rest = substr(rest, RSTART + RLENGTH)
            w = (call ~ /^_mm512_/) ? 64 : (call ~ /^_mm256_/) ? 32 : 16
            pending(rest, w, 0)
            check(operand(rest), w)
        }
        # *(__mNNNi *) x and ((__mNNNi *) x)[i]
        rest = c
        while (match(rest, /(\*[ \t]*\(*|\([ \t]*)\([ \t]*(const[ \t]+)?__m(128|256|512)[id]?([ \t]+const)?[ \t]*\*[ \t]*\)/)) {
            cast = substr(rest, RSTART, RLENGTH)
            rest = substr(rest, RSTART + RLENGTH)
            w = cast
            sub(/.*__m/, "", w)
            sub(/[^0-9].*/, "", w)
            w = w / 8
            if (cast ~ /^\*/) {
                pending(rest, w, 0)
                check(operand(rest), w)
            } else if (match(rest, /^[ \t]*&?[ \t]*[A-Za-z_][A-Za-z_0-9]*[ \t]*\)[ \t]*\[/)) {
                check(operand(rest), w)
            } else {
                pending(rest, w, 1)
            }
        }
        if (!lead_close) close_to(depth_min)
        depth = depth_end
        if (depth < 0 || c ~ /^}/) depth = 0
    }' "$1"
}

violations=""
for f in "${sources[@]}"; do
    v="$(lint_file "$f")"
    [[ -z $v ]] || violations+="$v"$'\n'
done

if [[ -n $violations ]]; then
    echo "FAIL: simd_aligned_load_lint"
    printf '%s' "${violations//$repo_root\//}"
    exit 1
fi
echo "PASS: simd_aligned_load_lint (every array accessed with an aligned SIMD load or store is declared at least that aligned; ${#sources[@]} files scanned)"
