#!/usr/bin/env bash
# test/regression/exit_safe_mutex_lint_selftest.sh
#
# Regression: exit_safe_mutex_lint.sh still flags a mutex or condition variable
# held by value or by an owner, and still accepts the never-destroyed idiom, a
# lock, and one marked `not static`. On a healthy tree the lint prints PASS,
# which is also what it prints once its matcher stops matching; the fixtures
# below tell the two apart.
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/../.."

lint="test/regression/exit_safe_mutex_lint.sh"
fixture_root="$(mktemp -d)"
trap 'rm -rf "$fixture_root"' EXIT

failures=0

# Run the lint over a fixture directory holding `content` as its one source,
# and check the verdict: FLAG (exit 1) or PASS (exit 0).
check_src() {
    local description="$1" expected="$2" content="$3"
    local dir="$fixture_root/case"

    rm -rf "$dir"
    mkdir -p "$dir"
    printf '%s\n' "$content" > "$dir/fixture.cpp"

    local output status verdict
    output="$(bash "$lint" "$dir" 2>&1)" && status=0 || status=$?
    case "$status" in
        0) verdict=PASS ;;
        1) verdict=FLAG ;;
        *) verdict="ERROR(exit $status)" ;;
    esac

    if [[ $verdict == "$expected" ]]; then
        echo "  ok   $description -> $verdict"
    else
        echo "  FAIL $description: expected $expected, got $verdict" >&2
        printf '%s\n' "$output" | sed 's/^/       /' >&2
        failures=$((failures + 1))
    fi
}

# What #991 fixed, and other ways to own one.
check_src "namespace-scope static mutex" FLAG 'static std::mutex g_net_mtx;'
check_src "function-static mutex" FLAG $'void f() {\n    static std::mutex mtx;\n}'
check_src "namespace-scope mutex without static" FLAG 'std::mutex g_mtx;'
check_src "attribute before the type" FLAG '[[maybe_unused]] alignas(64) std::mutex m;'
check_src "const after the type" FLAG 'std::mutex const g_m;'
check_src "condition variable" FLAG 'static std::condition_variable g_cv;'
check_src "condition_variable_any" FLAG 'static std::condition_variable_any g_cv;'
check_src "recursive mutex" FLAG 'static std::recursive_mutex g_rm{};'
check_src "timed mutex" FLAG 'static std::timed_mutex g_tm;'
check_src "recursive timed mutex" FLAG 'static std::recursive_timed_mutex g_tm;'
check_src "shared mutex" FLAG 'static std::shared_mutex g_sm;'
check_src "shared timed mutex" FLAG 'static std::shared_timed_mutex g_sm;'
check_src "unique_ptr owner" FLAG 'static std::unique_ptr<std::mutex> g_mtx;'
check_src "unique_ptr to an array" FLAG 'static std::unique_ptr<std::mutex[]> locks;'
check_src "container" FLAG 'static std::vector<std::mutex, std::allocator<std::mutex>> locks(8);'
check_src "auto owner built by a factory" FLAG 'static auto owner = std::make_unique<std::mutex>();'
check_src "alias" FLAG 'using Lock = std::mutex;'
check_src "unmarked local" FLAG $'void f() {\n    std::mutex vmin_mx;\n}'
check_src "code after a block comment" FLAG '/* once */ static std::mutex g_mtx;'
check_src "code after the end of a multi-line comment" FLAG $'/* Process-wide lock.\n */ static std::mutex g_mtx;'
check_src "code after a comment opener in a string" FLAG $'const char *glob = "dir/*";\nstatic std::mutex g_mtx;'
check_src "code between a digit separator and a character" FLAG "int n = 1'000; static std::mutex g_mtx; char c = 'x';"
check_src "code after a hex digit separator" FLAG "int n = 0xff'ffu; static std::mutex g_mtx; char c = 'x';"
check_src "code after a prefixed character" FLAG "auto c = u8'\"'; static std::mutex g_mtx; auto d = u8'\"';"
check_src "code after a comment opener in a raw string" FLAG $'const char *doc = R"(\ndir/*\n)";\nstatic std::mutex g_mtx;'
check_src "code after a delimited raw string" FLAG $'auto d = u8R"x(\n)" /*\n)x"; static std::mutex g_mtx;'
check_src "a string continued on the next line" FLAG $'const char *glob = "dir/* \\\n";\nstatic std::mutex g_mtx;'
check_src "code after a comment opener in a // comment" FLAG $'// see dir/*\nstatic std::mutex g_mtx;'
check_src "by-value mutex after an accepted use" FLAG 'std::mutex &a = *new std::mutex; static std::mutex b;'
check_src "value declared after a pointer" FLAG 'static std::mutex *p, m;'
check_src "value declared after a reference" FLAG 'static std::mutex &r = *p, m;'
check_src "value declared after an initialized pointer" FLAG 'static std::mutex *p = new std::mutex(), m;'
check_src "value declared after a braced pointer" FLAG 'static std::mutex *p{nullptr}, m;'
check_src "value declared on the line after a pointer" FLAG $'static std::mutex *p,\n    m;'
check_src "value declared after a comma on the next line" FLAG $'static std::mutex *p\n    , m;'
check_src "declaration continued with a backslash" FLAG $'#define LOCK(name) static \\\n    std::mutex name;'
check_src "last line continued with a backslash" FLAG $'static std::mutex g_mtx; \\'
check_src "a mark on another line" FLAG $'// not static\nstatic std::mutex g_mtx;'
check_src "mark outside a comment" FLAG 'static std::mutex g_mtx("not static");'
# What the lint must accept.
check_src "never destroyed (reference to a leaked mutex)" PASS 'static std::mutex &g_mtx = *new std::mutex;'
check_src "accessor building it on first use" PASS 'static std::mutex &g_mtx() { static std::mutex *m = new std::mutex; return *m; }'
check_src "auto pointer to a leaked mutex" PASS 'static auto m = new std::mutex;'
check_src "nonthrowing new" PASS 'static auto m = new (std::nothrow) std::mutex;'
check_src "new of a const mutex" PASS 'static auto m = new const std::mutex;'
check_src "a string continued on the next line, no mutex" PASS $'const char *s = "ordinary /* \\\ntext";'
check_src "pointer to a leaked array" PASS 'static std::mutex *g_locks = new std::mutex[8];'
check_src "pointer to a const mutex" PASS 'static std::mutex const *g_mtx = new std::mutex;'
check_src "reference parameter" PASS 'static void f(std::mutex &mu, int n);'
check_src "reference parameter before another on its line" PASS $'static void f(std::mutex &mu, int n,\n              int m);'
check_src "container of pointers" PASS 'static std::vector<std::mutex *> *locks;'
check_src "lock guard" PASS $'void f() {\n    std::lock_guard<std::mutex> lk(g_mtx());\n}'
check_src "unique lock" PASS 'std::unique_lock<std::shared_mutex> lk(g_mtx());'
check_src "local marked not static" PASS 'std::mutex vmin_mx; // a local, not static'
check_src "member marked not static" PASS 'std::mutex mu; /* not static */'
check_src "pthread mutex" PASS 'static pthread_mutex_t g_mu = PTHREAD_MUTEX_INITIALIZER;'
check_src "in a // comment" PASS '// static std::mutex g_mtx;'
check_src "in a block comment" PASS $'/* old:\n * static std::mutex g_mtx;\n */'
check_src "in a block comment without leading stars" PASS $'/* old:\n   static std::mutex g_mtx;\n   */'
check_src "in a string literal" PASS 'const char *msg = "static std::mutex g_mtx;";'
check_src "in a raw string" PASS $'const char *doc = R"(\nstatic std::mutex g_mtx;\n)";'
check_src "after a quote character" PASS $'char q = \'"\'; // static std::mutex "g_mtx;'
check_src "static once_flag (no destructor to fear)" PASS 'static std::once_flag g_once;'

# Nothing to scan must fail, not pass.
empty="$fixture_root/empty"
mkdir -p "$empty"
status=0
bash "$lint" "$empty" > /dev/null 2>&1 || status=$?
if ((status != 1)); then
    echo "  FAIL a tree with no sources: expected exit 1, got $status" >&2
    failures=$((failures + 1))
else
    echo "  ok   a tree with no sources -> FLAG"
fi

if ((failures > 0)); then
    echo "FAIL: exit_safe_mutex_lint_selftest ($failures case(s))" >&2
    exit 1
fi
echo "PASS: exit_safe_mutex_lint.sh accepts and rejects every fixture as expected"
