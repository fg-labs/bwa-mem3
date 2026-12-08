#!/usr/bin/env bash
# test/regression/simd_aligned_load_lint_selftest.sh
#
# Regression: simd_aligned_load_lint.sh still recognises an array read with an
# aligned SIMD load or store wider than the array's declared alignment.
#
# On a healthy tree the lint prints PASS, which is also what it prints once its
# matcher stops matching. The only way to tell the two apart is to hand it
# sources it must flag and sources it must accept, and check each verdict.
# Fixtures are generated here: each case is a few lines of C++.
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

lint="test/regression/simd_aligned_load_lint.sh"
fixture_root="$(mktemp -d)"
trap 'rm -rf "$fixture_root"' EXIT

failures=0

# check_case <description> <FLAG|PASS> <file contents> [path]: run the lint
# over a fixture directory holding one source file (at path, default
# kernel.cpp) and check its verdict.
check_case() {
    local description="$1" expected="$2" content="$3" path="${4:-kernel.cpp}"
    local dir="$fixture_root/case" rc=0
    rm -rf "$dir"
    mkdir -p "$(dirname "$dir/$path")"
    printf '%s\n' "$content" > "$dir/$path"
    bash "$lint" "$dir" > "$fixture_root/out" 2>&1 || rc=$?
    # A FLAG must be a finding, not some other exit-1 failure.
    local ok=1
    if [[ $expected == FLAG ]]; then
        { [[ $rc -eq 1 ]] && grep -q 'aligned SIMD load or store' "$fixture_root/out"; } || ok=0
    else
        [[ $rc -eq 0 ]] || ok=0
    fi
    if ((ok == 0)); then
        echo "  $description: expected $expected, lint exited $rc:"
        sed 's/^/    /' "$fixture_root/out"
        failures=$((failures + 1))
    fi
}

check_case "unaligned uint16_t array, 256-bit load" FLAG '
    uint16_t tlen[SIMD_WIDTH16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);'
check_case "unaligned array, 128-bit load, no spaces" FLAG '
    int32_t lens[4];
    __m128i t = _mm_load_si128((__m128i*)lens);'
check_case "unaligned array, 512-bit load through a const cast" FLAG '
    uint8_t q[64];
    __m512i t = _mm512_load_si512((const __m512i *) q);'
check_case "parenthesized operand" FLAG '
    uint16_t tlen[SIMD_WIDTH16];
    __m256i t = _mm256_load_si256((__m256i *)(tlen));'
check_case "operand with an offset" FLAG '
    uint8_t buf[128];
    __m256i t = _mm256_load_si256((__m256i *)(buf + 32));'
check_case "address of an element" FLAG '
    int16_t v[32];
    __m128i t = _mm_load_si128((__m128i *) &v[8]);'
check_case "aligned below the load width" FLAG '
    uint16_t tlen[SIMD_WIDTH16] __attribute__((aligned(16)));
    __m256i t = _mm256_load_si256((__m256i *) tlen);'
check_case "alignas below the load width" FLAG '
    alignas(32) uint8_t q[64];
    __m512i t = _mm512_load_si512((__m512i *) q);'
check_case "aligned attribute" PASS '
    uint16_t tlen[SIMD_WIDTH16] __attribute((aligned(64)));
    __m256i t = _mm256_load_si256((__m256i *) tlen);'
check_case "aligned __attribute__ and alignas" PASS '
    uint16_t a[16] __attribute__((aligned(32)));
    alignas(64) uint8_t b[64];
    __m256i x = _mm256_load_si256((__m256i *) a);
    __m512i y = _mm512_load_si512((__m512i *) b);'
check_case "aligned to exactly the load width" PASS '
    uint8_t q[32] __attribute((aligned(32)));
    __m256i t = _mm256_load_si256((__m256i *)(q + 0));'
check_case "symbolic alignment" PASS '
    uint8_t q[SIMD_WIDTH8] __attribute__((aligned(SIMD_WIDTH8)));
    __m256i t = _mm256_load_si256((__m256i *) q);'
check_case "unaligned array read only with an unaligned load" PASS '
    uint16_t tlen[SIMD_WIDTH16];
    __m256i t = _mm256_loadu_si256((__m256i *) tlen);'
check_case "each function is judged by its own declaration" PASS '
static void k32() {
    uint8_t m[32] __attribute((aligned(32)));
    __m256i t = _mm256_load_si256((__m256i *) m);
}
static void k16() {
    uint8_t m[16] __attribute((aligned(16)));
    __m128i t = _mm_load_si128((__m128i *) m);
}'
check_case "an aligned declaration in an earlier function does not cover a later one" FLAG '
static void k32() {
    uint8_t m[32] __attribute((aligned(32)));
    __m256i t = _mm256_load_si256((__m256i *) m);
}
static void k16() {
    uint8_t m[32];
    __m256i t = _mm256_load_si256((__m256i *) m);
}'
check_case "a parameter is not a local declaration" PASS '
static void k(uint16_t qlen[], int n) {
    __m256i t = _mm256_load_si256((__m256i *) qlen);
}'

check_case "declaration with an initializer" FLAG '
    int16_t temp[32] = {0};
    __m512i t = _mm512_load_si512((__m512i *) temp);'
check_case "second declarator of a comma list" FLAG '
    int16_t minsc[SIMD_WIDTH16] __attribute__((aligned(64))) = {0}, endsc[SIMD_WIDTH16] = {0};
    __m512i a = _mm512_load_si512((__m512i*) minsc);
    __m512i b = _mm512_load_si512((__m512i*) endsc);'
check_case "first declarator of a comma list" FLAG '
    int16_t minsc[SIMD_WIDTH16] = {0}, endsc[SIMD_WIDTH16] __attribute__((aligned(64))) = {0};
    __m512i a = _mm512_load_si512((__m512i*) minsc);'
check_case "each declarator of a comma list aligned" PASS '
    int16_t minsc[32] __attribute__((aligned(64))) = {0}, endsc[32] __attribute__((aligned(64))) = {0};
    __m512i a = _mm512_load_si512((__m512i*) minsc);
    __m512i b = _mm512_load_si512((__m512i*) endsc);'
check_case "a leading alignas covers every declarator" PASS '
    alignas(64) int16_t a[32], b[32] = {0};
    __m512i x = _mm512_load_si512((__m512i *) a);
    __m512i y = _mm512_load_si512((__m512i *) b);'
check_case "aligned initialized declaration read without a cast" PASS '
    int8_t temp[SIMD_WIDTH8] __attribute((aligned(64))) = {0};
    __m512i t = _mm512_load_si512(temp);'
check_case "initializer continued on the next line" FLAG '
    int16_t temp[16] = {
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16};
    __m256i t = _mm256_load_si256((__m256i *) temp);'
check_case "load without a cast" FLAG '
    int8_t temp[64];
    __m512i t = _mm512_load_si512(temp);'
check_case "cast with const after the vector type" FLAG '
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i const *) tlen);'
check_case "reinterpret_cast operand" FLAG '
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256(reinterpret_cast<const __m256i *>(tlen));'
check_case "aligned store" FLAG '
    uint16_t tlen[16];
    _mm256_store_si256((__m256i *) tlen, v);'
check_case "aligned 512-bit epi32 store" FLAG '
    int32_t out[16];
    _mm512_store_epi32(out, v);'
check_case "aligned float load" FLAG '
    float f[4];
    __m128 t = _mm_load_ps(f);'
check_case "dereference through a vector pointer" FLAG '
    uint16_t tlen[16];
    __m256i t = *(__m256i *) tlen;'
check_case "subscript through a vector pointer" FLAG '
    uint8_t q[64];
    __m128i t = ((__m128i *) q)[2];'
check_case "aligned array dereferenced through a vector pointer" PASS '
    uint16_t tlen[16] __attribute__((aligned(32)));
    __m256i t = *(__m256i *) tlen;'
check_case "unaligned store" PASS '
    uint16_t tlen[16];
    _mm256_storeu_si256((__m256i *) tlen, v);'
check_case "\"aligned\" inside an identifier is not an attribute" FLAG '
    uint16_t unaligned_buf[16];
    __m256i t = _mm256_load_si256((__m256i *) unaligned_buf);'
check_case "\"aligned\" in a line comment is not an attribute" FLAG '
    uint16_t tlen[16]; // must be aligned(32) for the load below
    __m256i t = _mm256_load_si256((__m256i *) tlen);'
check_case "\"aligned\" in a block comment is not an attribute" FLAG '
    uint16_t tlen[16]; /* __attribute__((aligned(32))) */
    __m256i t = _mm256_load_si256((__m256i *) tlen);'
check_case "a commented-out load is not an access" PASS '
    uint16_t tlen[16];
    // __m256i t = _mm256_load_si256((__m256i *) tlen);
    /* _mm256_store_si256((__m256i *) tlen, v); */'
check_case "a struct member is not the local array" PASS '
    uint8_t s[64];
    __m256i t = _mm256_load_si256((__m256i *) s.buf);'
check_case "an aligned inner namesake does not cover the outer array after its block" FLAG '
static void k() {
    uint16_t tlen[16];
    if (n) {
        uint16_t tlen[16] __attribute__((aligned(32)));
        __m256i a = _mm256_load_si256((__m256i *) tlen);
    }
    __m256i b = _mm256_load_si256((__m256i *) tlen);
}'
check_case "an unaligned inner namesake does not taint the outer array after its block" PASS '
static void k() {
    uint16_t tlen[16] __attribute__((aligned(32)));
    for (int i = 0; i < n; i++) {
        uint16_t tlen[16];
        __m256i a = _mm256_loadu_si256((__m256i *) tlen);
    }
    __m256i b = _mm256_load_si256((__m256i *) tlen);
}'
check_case "an unaligned inner namesake is checked inside its block" FLAG '
static void k() {
    uint16_t tlen[16] __attribute__((aligned(32)));
    if (n) {
        uint16_t tlen[16];
        __m256i a = _mm256_load_si256((__m256i *) tlen);
    }
}'
check_case "a brace in a string or character literal does not close a block" FLAG '
static void k() {
    uint16_t tlen[16];
    if (n) {
        uint16_t tlen[16] __attribute__((aligned(32)));
        printf("}\n");
        char c = '"'"'}'"'"';
    }
    __m256i b = _mm256_load_si256((__m256i *) tlen);
}'
check_case "a comment opened on a function's closing line is still a comment" PASS '
static void k32() {
    uint8_t m[32] __attribute((aligned(32)));
} /* the next function:
static void k16() {
    uint8_t m[32];
    __m256i t = _mm256_load_si256((__m256i *) m);
} */'
check_case "ordinary string control does not hide an aligned load" FLAG '
static void k() {
    printf("ok");
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);
}'
check_case "a block-comment marker in a string does not hide later code" FLAG '
static void k() {
    printf("/*");
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);
}'
check_case "a line-comment marker in a string does not hide same-line code" FLAG '
static void k() {
    uint16_t tlen[16];
    printf("//"); __m256i t = _mm256_load_si256((__m256i *) tlen);
}'
check_case "an escaped quote does not end a string before its comment marker" FLAG '
static void k() {
    printf("escaped \" /*");
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);
}'
check_case "an escaped backslash does not escape the closing quote" FLAG '
static void k() {
    printf("\\"); /* real comment */
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);
}'
check_case "a comment marker in a character literal does not hide later code" FLAG '
static void k() {
    int marker = '"'"'/*'"'"';
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);
}'
check_case "an escaped character quote does not hide later code" FLAG "
static void k() {
    char quote = '\\''; /* real comment */
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);
}"
check_case "a prefixed character literal is not a numeric digit separator" FLAG "
static void k() {
    char8_t marker = u8'a';
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);
}"
check_case "a numeric digit separator does not open a character literal" FLAG "
static void k() {
    uint64_t count = 1'000;
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);
}"
check_case "hexadecimal digit separators do not open character literals" FLAG "
static void k() {
    uint64_t count = 0xdead'beef;
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);
}"
check_case "a closing brace in a block comment does not reset declarations" FLAG '
static void k() {
    uint16_t tlen[16];
    /* a comment containing a function-like closing brace:
}
    */
    __m256i t = _mm256_load_si256((__m256i *) tlen);
}'
check_case "an inner pointer shadows an unaligned outer array" PASS '
static void k() {
    uint8_t a[32];
    if (n) {
        uint8_t *a = aligned_external;
        __m256i t = _mm256_load_si256((__m256i *) a);
    }
}'
check_case "a pointer adjacent to its type shadows the outer array" PASS '
static void k() {
    uint8_t a[32];
    if (n) {
        uint8_t*a = aligned_external;
        __m256i t = _mm256_load_si256((__m256i *) a);
    }
}'
check_case "an array of pointers still needs aligned storage" FLAG '
static void k() {
    uint8_t *a[32];
    __m256i t = _mm256_load_si256((__m256i *) a);
}'
check_case "closing a pointer scope restores the outer array" FLAG '
static void k() {
    uint8_t a[32];
    if (n) {
        uint8_t *a = aligned_external;
        __m256i t = _mm256_load_si256((__m256i *) a);
    }
    __m256i t = _mm256_load_si256((__m256i *) a);
}'
check_case "a qualified pointer in a comma list shadows the outer array" PASS '
static void k() {
    uint8_t a[32];
    if (n) {
        uint8_t b[32], * const a = aligned_external;
        __m256i t = _mm256_load_si256((__m256i *) a);
    }
}'
check_case "an aligned outer array is restored after pointer shadowing" PASS '
static void k() {
    alignas(32) uint8_t a[32];
    if (n) {
        uint8_t *a = aligned_external;
        __m256i t = _mm256_load_si256((__m256i *) a);
    }
    __m256i t = _mm256_load_si256((__m256i *) a);
}'
check_case "aligned call split across lines" FLAG '
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256(
        (const __m256i *) tlen);'
check_case "unaligned call split across lines" PASS '
    uint16_t tlen[16];
    __m256i t = _mm256_loadu_si256(
        (const __m256i *) tlen);'
check_case "dereference through a vector pointer split across lines" FLAG '
    uint16_t tlen[16];
    __m256i t = *(__m256i *)
        tlen;'
check_case "std::-qualified element type" FLAG '
    std::uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);'
check_case "kernel in a subdirectory" FLAG '
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);' sub/dir/kernel.cpp
check_case "kernel in a .cc file" FLAG '
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);' kernel.cc

check_case "a source filename containing spaces and a newline is scanned" FLAG '
    uint16_t tlen[16];
    __m256i t = _mm256_load_si256((__m256i *) tlen);' $'space and\nnewline.cpp'

# Emit a valid filename list, then optionally fail. Both producers must succeed
# before any discovery results can be trusted, even when the list is nonempty.
check_discovery() {
    local tool="$1" fail="$2" real_tool rc=0
    local bin="$fixture_root/discovery-bin" dir="$fixture_root/discovery"
    real_tool="$(command -v "$tool")"
    rm -rf "$bin"
    mkdir -p "$bin" "$dir"
    printf 'void k() {}\n' > "$dir/kernel.cpp"
    {
        printf '%s\n' '#!/usr/bin/env bash' 'set -euo pipefail'
        printf '%q "$@"\n' "$real_tool"
        if [[ $fail == 1 ]]; then
            printf '%s\n' 'echo "injected discovery failure after output" >&2' 'exit 17'
        fi
    } > "$bin/$tool"
    chmod +x "$bin/$tool"
    PATH="$bin:$PATH" bash "$lint" "$dir" > "$fixture_root/out" 2>&1 || rc=$?
    local ok=1
    if [[ $fail == 1 ]]; then
        { [[ $rc -eq 1 ]] && grep -q '^FAIL: simd_aligned_load_lint: source discovery failed' "$fixture_root/out" \
            && ! grep -q '^PASS:' "$fixture_root/out"; } || ok=0
    else
        { [[ $rc -eq 0 ]] && grep -q '^PASS: simd_aligned_load_lint .*; 1 files scanned)' "$fixture_root/out"; } || ok=0
    fi
    if ((ok == 0)); then
        echo "  $tool discovery (injected failure=$fail): unexpected verdict (exit $rc):"
        sed 's/^/    /' "$fixture_root/out"
        failures=$((failures + 1))
    fi
}
check_discovery find 0
check_discovery find 1
check_discovery sort 0
check_discovery sort 1

# A tree with no C/C++ sources must fail, not PASS having linted nothing.
empty="$fixture_root/empty"
mkdir -p "$empty"
printf 'not a source\n' > "$empty/README.md"
rc=0
bash "$lint" "$empty" > "$fixture_root/out" 2>&1 || rc=$?
if [[ $rc -ne 1 ]] || ! grep -q 'nothing was linted' "$fixture_root/out"; then
    echo "  a tree with no sources: expected FAIL (nothing was linted), lint exited $rc:"
    sed 's/^/    /' "$fixture_root/out"
    failures=$((failures + 1))
fi

if ((failures > 0)); then
    echo "FAIL: simd_aligned_load_lint_selftest ($failures case(s) misjudged)"
    exit 1
fi
echo "PASS: simd_aligned_load_lint_selftest (the lint flags arrays aligned below the aligned loads and stores that access them, in each declaration and operand form, accepts the rest, and fails on a tree with no sources)"
