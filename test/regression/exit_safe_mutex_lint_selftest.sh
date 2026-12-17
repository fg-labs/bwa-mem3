#!/usr/bin/env bash
# test/regression/exit_safe_mutex_lint_selftest.sh
#
# Regression: exit_safe_mutex_lint.sh still flags a static, thread_local or
# namespace-scope mutex or condition variable held by value or by an owning
# wrapper, and still accepts the never-destroyed idiom, locals and members. On
# a healthy tree the lint prints PASS, which is also what it prints once its
# matcher stops matching; the fixtures below tell the two apart.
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

# What #991 fixed, in each shape it took.
check_src "namespace-scope static mutex" FLAG 'static std::mutex g_net_mtx;'
check_src "aligned static mutex" FLAG 'static std::mutex   g_ks_net_mtx;'
check_src "function-static mutex" FLAG $'void f() {\n    static std::mutex mtx;\n}'
check_src "namespace-scope mutex without static" FLAG 'std::mutex g_mtx;'
check_src "static condition variable" FLAG 'static std::condition_variable g_cv;'
check_src "static recursive mutex, braced" FLAG 'static std::recursive_mutex g_rm{};'
check_src "static shared mutex" FLAG 'static std::shared_mutex g_sm;'
check_src "class-static member" FLAG $'struct S {\n    static std::mutex m;\n};'
check_src "inline namespace-scope mutex" FLAG 'inline std::mutex g_mtx;'
check_src "comma list" FLAG 'static std::mutex g_a, g_b;'
check_src "comma list after a pointer" FLAG 'static std::mutex *p = nullptr, m;'
check_src "comma list after a reference" FLAG 'static std::mutex &r = *new std::mutex, m;'
check_src "comma list after two pointers, namespace scope" FLAG 'std::mutex *a, *b = nullptr, c;'
check_src "comma list after a pointer to a wrapper" FLAG 'static std::unique_ptr<std::mutex> *p, q;'
check_src "comma list after a pointer, function-static" FLAG $'void f() {\n    static std::condition_variable *p = nullptr, cv;\n}'
check_src "unique_ptr owning a mutex" FLAG 'static std::unique_ptr<std::mutex> g_mtx = std::make_unique<std::mutex>();'
check_src "shared_ptr owning a mutex" FLAG 'std::shared_ptr<std::mutex> g_mtx;'
check_src "vector of mutexes" FLAG 'static std::vector<std::mutex> g_locks(8);'
check_src "array of condition variables" FLAG 'static std::array<std::condition_variable, 4> g_cvs;'
check_src "deque of mutexes" FLAG 'std::deque<std::mutex> g_locks;'
check_src "optional mutex, function-static" FLAG $'void f() {\n    static std::optional<std::mutex> m;\n}'
check_src "vector of unique_ptr to mutex" FLAG 'static std::vector<std::unique_ptr<std::mutex>> g_locks;'
check_src "anonymous namespace on one line" FLAG 'namespace { std::mutex g_m; }'
check_src "named namespace on one line" FLAG 'namespace foo { std::mutex g_m; }'
check_src "indented namespace body" FLAG $'namespace foo {\n    std::mutex g_m;\n}'
check_src "nested namespaces, brace on its own line" FLAG $'namespace foo\n{\nnamespace {\n    std::condition_variable g_cv;\n}\n}'
check_src "extern \"C\" block" FLAG $'extern "C" {\n    std::mutex g_m;\n}'
check_src "namespace-scope thread_local" FLAG 'thread_local std::mutex g_tl;'
check_src "function-local thread_local" FLAG $'void f() {\n    thread_local std::mutex m;\n}'
check_src "static after a local on one line" FLAG 'void f() { std::mutex local; static std::mutex shared; }'
check_src "namespace-scope mutex after a local on one line" FLAG $'namespace foo {\nvoid f() { std::mutex a; } std::mutex g_m;\n}'
check_src "aligned namespace-scope mutex" FLAG 'alignas(64) std::mutex g_m;'
check_src "aligned namespace-scope mutex in a namespace" FLAG $'namespace foo {\n    alignas(64) std::condition_variable g_cv;\n}'
check_src "comma list after a pointer, template call in the initializer" FLAG 'static std::mutex *p = make<int, long>(), m;'
check_src "comma list after a pointer, comparison in the initializer" FLAG 'static std::mutex *p = flag<1 ? nullptr : nullptr, m;'
check_src "comma list after a pointer, unclosed comparison in the initializer" FLAG 'static std::mutex *p = a<b, m;'
check_src "vector of mutexes with a named size" FLAG 'static std::vector<std::mutex> g_locks(kNumLocks);'
check_src "vector of mutexes sized by a conversion" FLAG 'static std::vector<std::mutex> locks(int(8));'
check_src "vector of mutexes sized by a spaced conversion" FLAG 'static std::vector<std::mutex> locks(long (8));'
check_src "const after the wrapper type" FLAG 'static std::unique_ptr<std::mutex> const g_mtx(new std::mutex);'
check_src "const after the mutex type, namespace scope" FLAG 'std::mutex const g_m;'
check_src "comma list after a pointer to a const mutex" FLAG 'static std::mutex const *p = nullptr, m;'
check_src "object after a function declarator sharing its type" FLAG 'std::unique_ptr<std::mutex> make_mutex(), held;'
check_src "object after a function with parameters sharing its type" FLAG 'static std::unique_ptr<std::mutex> make_mutex(int n), held;'
check_src "column-0 mutex after an #if leaves the braces unbalanced" FLAG $'#if A\nvoid f(int x) {\n#else\nvoid f() {\n#endif\n}\nstd::mutex g_m;'
# What the lint must accept.
check_src "never destroyed (reference to a leaked mutex)" PASS 'static std::mutex &g_mtx = *new std::mutex;'
check_src "pointer to a leaked mutex" PASS 'static std::mutex *g_mtx = new std::mutex;'
check_src "comma list of pointers only" PASS 'static std::mutex *g_a = nullptr, *g_b, &g_c = *new std::mutex;'
check_src "pointer with a comma in its initializer" PASS 'static std::mutex *g_mtx = make(1, 2);'
check_src "pointer as a template argument" PASS 'static std::pair<std::mutex *, int> g_p;'
check_src "reference parameter of a static function" PASS 'static void f(std::mutex &mu, int n);'
check_src "local pointers in a static function, one line" PASS 'static void f() { std::mutex *a, *b; }'
check_src "accessor building it on first use" PASS 'static std::mutex &g_mtx() { static std::mutex *m = new std::mutex; return *m; }'
check_src "local mutex" PASS $'void f() {\n    std::mutex vmin_mx;\n}'
check_src "member mutex" PASS $'struct Pool {\n    std::mutex mu;\n};'
check_src "pthread mutex" PASS 'static pthread_mutex_t g_mu = PTHREAD_MUTEX_INITIALIZER;'
check_src "lock guard over a static" PASS $'void f() {\n    std::lock_guard<std::mutex> lk(g_mtx);\n}'
check_src "in a // comment" PASS '// static std::mutex g_mtx;'
check_src "in a block comment" PASS $'/* old:\n * static std::mutex g_mtx;\n */'
check_src "static once_flag (no destructor to fear)" PASS 'static std::once_flag g_once;'
check_src "function-local reference to a leaked mutex" PASS $'void f() {\n    static std::mutex &mtx = *new std::mutex;\n}'
check_src "member of a heap-leaked object" PASS $'struct Pool {\n    std::mutex mu;\n};\nPool &pool() { static Pool *p = new Pool(); return *p; }'
check_src "member of a class in a namespace" PASS $'namespace foo {\nstruct Pool {\n    std::mutex mu;\n    std::vector<std::mutex> locks;\n};\n}'
check_src "local in a function in a namespace" PASS $'namespace {\nvoid f() {\n    std::mutex a, b;\n}\n}'
check_src "local in a static function, one line" PASS 'static void f() { std::mutex m; m.lock(); m.unlock(); }'
check_src "two locals on one line" PASS 'void f() { std::mutex a; std::condition_variable cv; }'
check_src "local vector of mutexes" PASS $'void f(int n) {\n    std::vector<std::mutex> locks(n);\n}'
check_src "pointer with a template call in its initializer" PASS 'static std::mutex *p = make<int, long>();'
check_src "function returning an owning wrapper" PASS 'std::unique_ptr<std::mutex> make_mutex();'
check_src "static function returning an owning wrapper, with parameters" PASS 'static std::unique_ptr<std::mutex> make_mutex(int n, const char *name);'
check_src "pointer with a nested template call in its initializer" PASS 'static std::mutex *p = make<std::pair<int, long>>(1, 2);'
check_src "function with an unnamed std:: parameter" PASS 'std::unique_ptr<std::mutex> make_mutex(std::size_t);'
check_src "function with unnamed std:: parameters" PASS 'std::unique_ptr<std::mutex> make_mutex(std::size_t, std::string);'
check_src "function with an unnamed pointer parameter" PASS 'static std::unique_ptr<std::mutex> make_mutex(Config *);'
check_src "function with a function-pointer parameter" PASS 'std::unique_ptr<std::mutex> make_mutex(int (*cb)(int));'
check_src "function taking a wrapper by reference" PASS 'std::shared_ptr<std::mutex> share(std::shared_ptr<std::mutex> &m);'
check_src "pointer to a const mutex" PASS 'static std::mutex const *g_mtx = new std::mutex;'
check_src "reference to a const leaked mutex" PASS 'static std::mutex const &g_mtx = *new std::mutex;'
check_src "by-value wrapper parameter of a static function" PASS 'static void consume(std::unique_ptr<std::mutex> m, int n);'
check_src "by-value wrapper as the last parameter of a static function" PASS 'static void consume(int n, std::shared_ptr<std::mutex> m);'
check_src "function-static after a by-value parameter on one line" FLAG 'static void f(std::unique_ptr<std::mutex> m, int n) { static std::mutex g; }'
check_src "column-0 local in a balanced function" PASS $'void f() {\nstd::mutex m;\nm.lock();\n}'
check_src "in a string literal" PASS 'const char *msg = "static std::mutex g_mtx;";'
check_src "after a closed block comment" PASS '/* static std::mutex g_a; */ int x;'

# Nothing to scan must fail, not pass.
empty="$fixture_root/empty"
mkdir -p "$empty"
if bash "$lint" "$empty" > /dev/null 2>&1; then
    echo "  FAIL a tree with no sources: expected FLAG, got PASS" >&2
    failures=$((failures + 1))
else
    echo "  ok   a tree with no sources -> FLAG"
fi

if ((failures > 0)); then
    echo "FAIL: exit_safe_mutex_lint_selftest ($failures case(s))" >&2
    exit 1
fi
echo "PASS: exit_safe_mutex_lint.sh accepts and rejects every fixture as expected"
