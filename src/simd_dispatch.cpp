// src/simd_dispatch.cpp
#include "simd_dispatch.h"
#include "kswv_small_narrow.h"
#include "bsw_small_narrow.h"
#include "rescue_env.h"   /* bwa3_env_pin01_parse */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <memory>
#include <atomic>
#include <mutex>
#include <array>
#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#include <cpuid.h>
#define BWA3_HAVE_CPUID_H 1
#endif

static int g_tier = BWAMEM3_TIER_NONE;
/* The host's floor capability: the highest tier whose non-kernel instruction
 * set (ARCH_FLAGS) the host has, which the host-floor precheck compares against
 * the build tier. Independent of BWAMEM3_FORCE_TIER, and of the extra subsets
 * only the kernel objects need (see bwamem3_x86_kernel_tier). */
static int g_host_capability = BWAMEM3_TIER_NONE;
static std::once_flag g_init_flag;

/* Build-time tier — what the compiler emitted for this TU and (because the
 * BASELINE_ARCH knob in the Makefile propagates ARCH_FLAGS into CXXFLAGS for
 * every non-kernel compile) what every non-kernel TU was compiled at. Used
 * at init time to flag a gap between the binary's build baseline and the
 * host's capability — when the host is more capable than the build, hot
 * non-kernel paths (chain extension, FMI walks, mate scoring) won't be
 * auto-vectorized at the higher width and the binary leaves measurable
 * performance on the table. The arm64 branch comes first because the
 * sse2neon shim sets the SSE feature macros, which would otherwise cause
 * the SSE branches to fire on aarch64. */
#if defined(__aarch64__) || defined(__ARM_NEON)
static constexpr int g_build_tier = BWAMEM3_TIER_NEON;
#elif defined(__AVX512BW__)
static constexpr int g_build_tier = BWAMEM3_TIER_AVX512BW;
#elif defined(__AVX2__)
static constexpr int g_build_tier = BWAMEM3_TIER_AVX2;
#elif defined(__AVX__)
static constexpr int g_build_tier = BWAMEM3_TIER_AVX;
#elif defined(__SSE4_2__)
static constexpr int g_build_tier = BWAMEM3_TIER_SSE42;
#elif defined(__SSE4_1__)
static constexpr int g_build_tier = BWAMEM3_TIER_SSE41;
#else
static constexpr int g_build_tier = BWAMEM3_TIER_NONE;
#endif

/* Pure helpers: rank a set of x86 CPU features (each 0 or 1) as a tier. They are
 * defined on every architecture so the unit tests can drive them anywhere.
 *
 * The floor tier is what the non-kernel translation units need. An
 * arch=avx512bw build compiles them with AVX-512 F and BW only (Makefile
 * ARCH_FLAGS), so VL and DQ do not count toward it.
 *
 * The kernel tier is the highest tier whose kernel objects the host can run.
 * The avx512bw kernels are also built with VL and DQ (Makefile
 * KERNEL_FLAGS_avx512bw), so that tier needs all three; a host without them
 * runs the avx2 kernels, which every build carries. */
static int x86_tier_ladder(int avx512bw, int avx2, int avx, int sse42, int sse41)
{
    if (avx512bw) return BWAMEM3_TIER_AVX512BW;
    if (avx2)     return BWAMEM3_TIER_AVX2;
    if (avx)      return BWAMEM3_TIER_AVX;
    if (sse42)    return BWAMEM3_TIER_SSE42;
    if (sse41)    return BWAMEM3_TIER_SSE41;
    return BWAMEM3_TIER_NONE;
}

extern "C" int bwamem3_x86_floor_tier(int avx512bw, int avx512vl, int avx512dq,
                                      int avx2, int avx, int sse42, int sse41)
{
    (void)avx512vl;
    (void)avx512dq;
    return x86_tier_ladder(avx512bw, avx2, avx, sse42, sse41);
}

extern "C" int bwamem3_x86_kernel_tier(int avx512bw, int avx512vl, int avx512dq,
                                       int avx2, int avx, int sse42, int sse41)
{
    return x86_tier_ladder(avx512bw && avx512vl && avx512dq, avx2, avx, sse42, sse41);
}

#if defined(__x86_64__) || defined(__i386__)
/* 1 when the host has the scalar extensions the avx2 and avx512bw tiers are
 * built with besides their vector ISA (Makefile X86_SCALAR_EXT_FLAGS): BMI1,
 * BMI2, LZCNT, MOVBE and POPCNT. Every AVX2 CPU has all five (Haswell, every
 * Zen), but a hypervisor can expose AVX2 while masking BMI, and such a host
 * must be refused cleanly instead of faulting on the first BMI instruction:
 * the non-kernel code of an avx2 or avx512bw build uses them too, so there is
 * no lower tier in the binary for it to fall back to. Read from CPUID
 * directly: GCC's __builtin_cpu_supports does not name LZCNT or MOVBE (Clang's
 * does), and this builds with both. */
static int g_x86_scalar_ext_missing = 0;
static int x86_has_scalar_ext(void)
{
#ifdef BWAMEM3_TESTING
    /* Test-only: BWAMEM3_TESTING_NO_SCALAR_EXT=1 reports the five extensions
     * missing, so host_floor_enforce.sh can check the refusal on an AVX2 host. */
    {
        const char *t = getenv("BWAMEM3_TESTING_NO_SCALAR_EXT");
        if (t != NULL && t[0] == '1') return 0;
    }
#endif
#ifdef BWA3_HAVE_CPUID_H
    unsigned a, b, c, d;
    if (!__get_cpuid(1, &a, &b, &c, &d)) return 0;
    const int movbe = (c >> 22) & 1, popcnt = (c >> 23) & 1;
    if (!__get_cpuid_count(7, 0, &a, &b, &c, &d)) return 0;
    const int bmi1 = (b >> 3) & 1, bmi2 = (b >> 8) & 1;
    if (!__get_cpuid(0x80000001u, &a, &b, &c, &d)) return 0;
    const int lzcnt = (c >> 5) & 1;
    return movbe && popcnt && bmi1 && bmi2 && lzcnt;
#else
#error "x86 builds need <cpuid.h> (GCC or Clang) for the BMI1/BMI2/LZCNT/MOVBE/POPCNT host check"
#endif
}

/* Reads CPUID once and ranks it twice: *floor_tier for the host-floor
 * precheck, *kernel_tier for kernel dispatch. */
static void detect_x86_tiers(int *floor_tier, int *kernel_tier)
{
    __builtin_cpu_init();
    /* The avx2 and avx512bw tiers are built with BMI1/BMI2/LZCNT/MOVBE/POPCNT
     * too; a host without them ranks as avx at most, below the avx2 floor. */
    const int scalar_ext = x86_has_scalar_ext();
    const int bw    = scalar_ext && __builtin_cpu_supports("avx512bw");
    const int vl    = __builtin_cpu_supports("avx512vl") != 0;
    const int dq    = __builtin_cpu_supports("avx512dq") != 0;
    const int avx2  = scalar_ext && __builtin_cpu_supports("avx2");
    const int avx   = __builtin_cpu_supports("avx") != 0;
    const int sse42 = __builtin_cpu_supports("sse4.2") != 0;
    const int sse41 = __builtin_cpu_supports("sse4.1") != 0;
    if (!scalar_ext && __builtin_cpu_supports("avx2")) g_x86_scalar_ext_missing = 1;
    *floor_tier  = bwamem3_x86_floor_tier(bw, vl, dq, avx2, avx, sse42, sse41);
    *kernel_tier = bwamem3_x86_kernel_tier(bw, vl, dq, avx2, avx, sse42, sse41);
}
#endif

const char *bwamem3_simd_tier_name(int tier)
{
    switch (tier) {
        case BWAMEM3_TIER_AVX512BW: return "avx512bw";
        case BWAMEM3_TIER_AVX2:     return "avx2";
        case BWAMEM3_TIER_AVX:      return "avx";
        case BWAMEM3_TIER_SSE42:    return "sse42";
        case BWAMEM3_TIER_SSE41:    return "sse41";
        case BWAMEM3_TIER_NEON:     return "neon";
        case BWAMEM3_TIER_NONE:     return "scalar";
        default:                    return "unknown";
    }
}

int bwamem3_simd_tier(void) { return g_tier; }

/* Internal: parse the same strings bwamem3_simd_tier_name returns (bwamem3_parse_tier_name). */
static int parse_tier_name(const char *name) { return bwamem3_parse_tier_name(name); }

/* Pure helper: returns 1 if host_tier can run a binary built at build_tier.
 * x86 tiers and NEON are orthogonal — a binary built for NEON cannot run on
 * x86 and vice versa, so cross-family always returns 0. NEON is its own
 * floor: NEON-on-NEON returns 1; anything else paired with NEON returns 0. */
extern "C" int bwamem3_check_host_floor(int host_tier, int build_tier)
{
    if (build_tier == BWAMEM3_TIER_NEON) {
        return host_tier == BWAMEM3_TIER_NEON ? 1 : 0;
    }
    if (host_tier == BWAMEM3_TIER_NEON) {
        return 0;  /* x86 build on NEON host: impossible by ELF, defensive */
    }
    return host_tier >= build_tier ? 1 : 0;
}

/* Pure helper: format the host-floor error message into a caller-provided
 * buffer. Returns the number of bytes written (excluding terminator), or
 * -1 if the buffer was too small or buf is NULL. When buf != NULL &&
 * bufsz > 0, the buffer is left NUL-terminated within its bounds on
 * any return path. Pure function — no I/O, no exit. */
extern "C" int bwamem3_format_host_floor_error(char *buf, size_t bufsz,
                                               int host_tier, int build_tier)
{
    if (buf == NULL || bufsz == 0) return -1;
    const char *host_name  = bwamem3_simd_tier_name(host_tier);
    const char *build_name = bwamem3_simd_tier_name(build_tier);
    /* avx2 is the lowest x86 build floor (the Makefile refuses any lower
     * BASELINE_ARCH), so the remedy depends on the host: a host at avx2 or
     * above (only reachable when the build is avx512bw) can run a binary
     * rebuilt down to its own tier; a host below avx2 cannot run any build. */
    char remedy[256];
    if (host_tier >= BWAMEM3_TIER_AVX2) {
        snprintf(remedy, sizeof(remedy),
                 "To run on this host, rebuild bwa-mem3 with BASELINE_ARCH=%s "
                 "(avx2 is the lowest supported floor), or use a binary built "
                 "for a lower SIMD floor.", host_name);
    } else {
        snprintf(remedy, sizeof(remedy),
                 "bwa-mem3's lowest supported floor is BASELINE_ARCH=avx2; this "
                 "host is below avx2 and cannot run bwa-mem3.");
    }
    int n = snprintf(buf, bufsz,
        "[E::bwamem3] this binary was compiled for SIMD floor %s and emits %s "
        "instructions in non-kernel translation units. The host CPU does not "
        "support %s (detected: %s). Running would SIGILL on the first %s "
        "instruction.\n"
        "\n"
        "%s\n",
        build_name, build_name, build_name, host_name, build_name, remedy);
    if (n < 0 || (size_t)n >= bufsz) {
        buf[bufsz - 1] = '\0';
        return -1;
    }
    return n;
}

/* Pure helper: the refusal for a host that reports AVX2 (or AVX-512BW) but
 * hides one of the scalar extensions the avx2 and avx512bw floors are built
 * with. It replaces bwamem3_format_host_floor_error's generic text, which would
 * call such a host "avx" and say it cannot run bwa-mem3 at all. Same buffer
 * contract as bwamem3_format_host_floor_error. */
extern "C" int bwamem3_format_scalar_ext_error(char *buf, size_t bufsz, int build_tier)
{
    if (buf == NULL || bufsz == 0) return -1;
    const char *build_name = bwamem3_simd_tier_name(build_tier);
    int n = snprintf(buf, bufsz,
        "[E::bwamem3] this host reports AVX2 but hides at least one of BMI1, BMI2, "
        "LZCNT, MOVBE and POPCNT (every AVX2 CPU has all five; a virtual machine "
        "can mask them). This binary's SIMD floor (%s) uses them in non-kernel "
        "translation units as well as in its avx2 and avx512bw kernels, so there "
        "is no lower tier in it to fall back to: running would SIGILL on the "
        "first such instruction.\n"
        "\n"
        "To run bwa-mem3 here, expose the host CPU's flags to the guest (for "
        "example, -cpu host in QEMU/KVM, or the host-passthrough CPU model in "
        "libvirt).\n",
        build_name);
    if (n < 0 || (size_t)n >= bufsz) {
        buf[bufsz - 1] = '\0';
        return -1;
    }
    return n;
}

extern "C" int bwamem3_host_meets_floor(void)
{
    bwamem3_simd_init();
    return bwamem3_check_host_floor(g_host_capability, g_build_tier);
}

extern "C" void bwamem3_enforce_host_floor(void)
{
    bwamem3_simd_init();
    if (!bwamem3_check_host_floor(g_host_capability, g_build_tier)) {
        char buf[1024];
#if defined(__x86_64__) || defined(__i386__)
        if (g_x86_scalar_ext_missing)
            bwamem3_format_scalar_ext_error(buf, sizeof(buf), g_build_tier);
        else
#endif
            bwamem3_format_host_floor_error(buf, sizeof(buf),
                                            g_host_capability, g_build_tier);
        fputs(buf, stderr);
        /* exit (not _exit) so stdio flushes before the process tears down. */
        exit(2);
    }

    /* The host meets the build floor, but a BWAMEM3_FORCE_TIER downgrade can
     * still have pushed the effective tier below AVX2 on x86: the force is a
     * downgrade-only knob (init_body applies it after g_tier = host tier), and
     * the host-floor check above keys off the raw host capability, not the
     * forced tier. The batched mate-rescue kswv kernel has no sub-AVX2
     * implementation -- getScores8()/getScores16() on the sse41/sse42/avx
     * tiers are exit() stubs -- so a paired-end run that reached mate rescue
     * would abort mid-run. Refuse up front with the same clean exit(2). Since
     * g_tier defaults to the host's kernel tier, which is at least avx2 on a
     * host that passed the precheck above (the floor is avx2 or higher, and a
     * host missing only AVX-512VL or DQ still runs the avx2 kernels), g_tier <
     * avx2 can only be a forced downgrade.
     * `version`/help never call this, so forcing a sub-AVX2 tier stays
     * available there for introspection. */
#if defined(__x86_64__) || defined(__i386__)
    if (g_tier < BWAMEM3_TIER_AVX2) {
        const char *force = getenv("BWAMEM3_FORCE_TIER");
        fprintf(stderr,
            "[E::bwamem3] BWAMEM3_FORCE_TIER=%s selects the %s tier, which has "
            "no batched mate-rescue kernel and is unsupported at runtime "
            "(a paired-end run would otherwise abort mid-alignment). avx2 is "
            "the lowest supported runtime tier -- unset BWAMEM3_FORCE_TIER or "
            "force avx2/avx512bw.\n",
            (force != NULL) ? force : "",
            bwamem3_simd_tier_name(g_tier));
        exit(2);
    }
#endif
}

/* Pure helper: the oldest CPU family each x86 build floor runs on, for the
 * `SIMD floor:` line. It names what the non-kernel code needs (avx512bw: AVX-512
 * F and BW, first in Skylake-X), not a psABI level: the floor check verifies
 * only the tier's own subsets, not the rest of an x86-64-v3 / -v4 set. */
extern "C" const char *bwamem3_simd_floor_label(int build_tier)
{
    switch (build_tier) {
      case BWAMEM3_TIER_AVX512BW: return "Skylake-X 2017+";
      case BWAMEM3_TIER_AVX2:     return "Haswell 2013+";
      case BWAMEM3_TIER_AVX:      return "Sandy Bridge 2011+";
      case BWAMEM3_TIER_SSE42:    return "Nehalem 2008+";
      case BWAMEM3_TIER_SSE41:    return "Penryn 2007+";
      default:                    return "scalar";
    }
}

extern "C" void bwamem3_print_version_simd(FILE *f)
{
    bwamem3_simd_init();

#if defined(__x86_64__) || defined(__i386__)
    fprintf(f, "SIMD floor: %s (%s); kernels: sse41 sse42 avx avx2 avx512bw\n",
            bwamem3_simd_tier_name(g_build_tier), bwamem3_simd_floor_label(g_build_tier));
#elif defined(__aarch64__) || defined(__ARM_NEON)
    fprintf(f, "SIMD floor: neon (aarch64 baseline); kernels: neon\n");
#else
    fprintf(f, "SIMD floor: scalar; kernels: scalar\n");
#endif

    /* Runtime line: reflects FORCE_TIER if set. When FORCE_TIER asks for
     * an unknown / up-tier / cross-family value, init_body() emits a
     * [W::*] warning and leaves g_tier unchanged — annotate the runtime
     * line as ", ignored" so the banner doesn't look like the request
     * was accepted. Comparison is on the parsed tier value, not the raw
     * string, so aliases like "sse4.2" / "sse42" both report correctly. */
    const char *force = getenv("BWAMEM3_FORCE_TIER");
    if (force != NULL && force[0] != '\0') {
        int requested_tier = parse_tier_name(force);
        const char *suffix = (requested_tier >= 0 && requested_tier == g_tier)
                             ? "" : ", ignored";
        fprintf(f, "SIMD runtime: %s (BWAMEM3_FORCE_TIER=%s%s)\n",
                bwamem3_simd_tier_name(g_tier), force, suffix);
    } else {
        fprintf(f, "SIMD runtime: %s (BWAMEM3_FORCE_TIER unset)\n",
                bwamem3_simd_tier_name(g_tier));
    }

    /* Optional warning when raw host capability is below build floor.
     * Goes to stderr (not f) to match the convention of every other
     * [W::*] warning in the codebase, and so 'bwa-mem3 version | grep ^SIMD'
     * in CI scripts isn't contaminated by the warning line. */
    if (!bwamem3_check_host_floor(g_host_capability, g_build_tier)) {
#if defined(__x86_64__) || defined(__i386__)
        if (g_x86_scalar_ext_missing) {
            fprintf(stderr, "[W::bwa-mem3] this host reports AVX2 but hides at least one "
                       "of BMI1, BMI2, LZCNT, MOVBE and POPCNT, which the binary's "
                       "floor (%s) also uses; 'bwa-mem3 mem' will refuse to run. "
                       "Expose the host CPU's flags to the guest to run it.\n",
                    bwamem3_simd_tier_name(g_build_tier));
            return;
        }
#endif
        fprintf(stderr, "[W::bwa-mem3] this host (%s) is below the binary's floor "
                   "(%s); 'bwa-mem3 mem' will refuse to run. avx2 is the lowest "
                   "supported floor.\n",
                bwamem3_simd_tier_name(g_host_capability),
                bwamem3_simd_tier_name(g_build_tier));
    }
}

/* The body of bwamem3_simd_init. Called at most once via std::call_once. */
static void bwamem3_simd_init_body(void)
{
    int kernel_capability;
#if defined(__x86_64__) || defined(__i386__)
    detect_x86_tiers(&g_host_capability, &kernel_capability);
#elif defined(__aarch64__) || defined(__ARM_NEON)
    g_host_capability = BWAMEM3_TIER_NEON;
    kernel_capability = BWAMEM3_TIER_NEON;
#else
    g_host_capability = BWAMEM3_TIER_NONE;
    kernel_capability = BWAMEM3_TIER_NONE;
#endif

#ifdef BWAMEM3_TESTING
    /* Test-only: BWAMEM3_TESTING_HOST_TIER overrides the detected host
     * capability (floor and kernel tier alike), so regression tests can
     * simulate too-old hosts without actually being on one. Production builds
     * (without -DBWAMEM3_TESTING) never compile this path. */
    {
        const char *injected = getenv("BWAMEM3_TESTING_HOST_TIER");
        if (injected != NULL && injected[0] != '\0') {
            int tier = parse_tier_name(injected);
            if (tier >= 0) {
                g_host_capability = tier;
                kernel_capability = tier;
            } else {
                fprintf(stderr, "[W::%s] ignoring BWAMEM3_TESTING_HOST_TIER=%s "
                                "(unknown tier)\n", __func__, injected);
            }
        }
    }
#endif

    g_tier = kernel_capability;

    /* Build-vs-host gap (debug-only).
     *
     * The per-tier kernel TUs (KERNEL_SRCS in the Makefile) are compiled
     * at every supported tier and dispatched correctly via this file, so
     * kernel calls (BSW, kswv, ksw_extend, sam_encode_*) will pick the
     * host's tier regardless of BASELINE_ARCH. Every non-kernel TU
     * (bwamem.cpp, bwamem_pair.cpp, FMI_search.cpp, fastmap.cpp, ...) is
     * compiled once at BASELINE_ARCH, so a build_tier < host_tier mismatch
     * means the compiler couldn't auto-vectorize those hot paths at the
     * higher width.
     *
     * Earlier versions of bwa-mem3 emitted a [W::] warning here promising
     * "10-15%% slower hot paths, rebuild with BASELINE_ARCH=<host_tier>
     * to recover". Empirically (c7a / c7i, a 5M-read WGS slice,
     * shm-warmed bare-metal) the gap is much smaller than that and the
     * recommendation is not always applicable:
     *   - avx2 -> avx512bw: c7a -2.2%%, c7i -0.7%% (wash, both cases)
     *   - avx2 -> avx512bw + -mprefer-vector-width=256 (the default for
     *     arch=avx512bw): c7a -4.4%%, c7i -0.7%%
     *   - sse41 -> avx2: ~+10-15%% on AVX2 hosts (the original PR #84
     *     measurement that motivated raising the default to avx2)
     * The "10-15%%" figure was the sse41->avx2 transition on AVX2-only
     * hosts; it does not generalize to avx2->avx512bw.
     *
     * The warning is now BWAMEM3_DEBUG_SIMD-gated to avoid spamming a
     * misleading recommendation in production logs. The per-stage tier
     * report below already covers the diagnostic case. */
#if defined(__x86_64__) || defined(__i386__)
    if (g_build_tier > BWAMEM3_TIER_NONE && g_build_tier < g_tier
        && getenv("BWAMEM3_DEBUG_SIMD")) {
        fprintf(stderr,
                "[M::%s] build baseline %s < host tier %s; non-kernel TUs "
                "compiled for %s. Hot kernel paths self-dispatch at host tier "
                "regardless. Rebuilding with BASELINE_ARCH=%s typically "
                "yields <2%% wall-time gain on AVX-512 hosts (PR #84's "
                "10-15%% figure was the sse41->avx2 transition).\n",
                __func__,
                bwamem3_simd_tier_name(g_build_tier),
                bwamem3_simd_tier_name(g_tier),
                bwamem3_simd_tier_name(g_build_tier),
                bwamem3_simd_tier_name(g_tier));
    }
#endif

    /* Optional override: BWAMEM3_FORCE_TIER=<name> downgrades only.
     * Up-tier requests would SIGILL on the first wider instruction. */
    const char *force = getenv("BWAMEM3_FORCE_TIER");
    if (force != NULL && force[0] != '\0') {
        int forced = parse_tier_name(force);
        if (forced < 0) {
            fprintf(stderr, "[W::%s] ignoring BWAMEM3_FORCE_TIER=%s (unknown tier)\n",
                    __func__, force);
        } else {
#if defined(__x86_64__) || defined(__i386__)
            /* Only x86 tiers are ordered; reject NEON forcing on x86. */
            if (forced == BWAMEM3_TIER_NEON) {
                fprintf(stderr, "[W::%s] ignoring BWAMEM3_FORCE_TIER=neon on x86\n", __func__);
            } else if (forced > g_tier) {
                fprintf(stderr, "[W::%s] ignoring BWAMEM3_FORCE_TIER=%s (host is %s; cannot up-tier)\n",
                        __func__, force, bwamem3_simd_tier_name(g_tier));
            } else {
                g_tier = forced;
            }
#else
            /* arm64 and scalar: allow only the matching tier or scalar. */
            if (forced != g_tier && forced != BWAMEM3_TIER_NONE) {
                fprintf(stderr, "[W::%s] ignoring BWAMEM3_FORCE_TIER=%s on this arch\n",
                        __func__, force);
            } else {
                g_tier = forced;
            }
#endif
        }
    }

    if (getenv("BWAMEM3_DEBUG_SIMD")) {
        fprintf(stderr, "[M::%s] SIMD tier: %s (build baseline: %s)\n",
                __func__,
                bwamem3_simd_tier_name(g_tier),
                bwamem3_simd_tier_name(g_build_tier));
    }
}

void bwamem3_simd_init(void)
{
    /* std::call_once: thread-safe, exactly-once execution of the init body.
     * Any number of concurrent callers will block until the running one
     * finishes, then return; subsequent calls are a single relaxed load. */
    std::call_once(g_init_flag, bwamem3_simd_init_body);
}

/* ── Per-tier kernel factory dispatch ──────────────────────────────────
 *
 * Each per-tier kernel TU compile produces a distinct concrete class
 * (BandedPairWiseSW_avx2 etc.). The factories below construct the right
 * one based on g_tier and return ownership via unique_ptr<IBandedPairWiseSW>
 * / unique_ptr<Ikswv>. On arm64 there's only one tier (NEON, unsuffixed)
 * so the factories construct the unmangled class directly.
 */

#include "bandedSWA.h"
#include "kswv.h"
#include "ksw.h"
#include "sam_encode.h"

/* See bandedSWA.h: defined here, in a TU built once (not per tier), so every kernel copy shares them. */
__thread uint64_t bsw_lane_band_narrow = 0;
void bsw_lane_band_note_narrow(void) { bsw_lane_band_narrow++; }

#if defined(__x86_64__) || defined(__i386__)

std::unique_ptr<IBandedPairWiseSW> make_banded_pair_wise_sw(
    int o_del, int e_del, int o_ins, int e_ins, int zdrop,
    int end_bonus, const int8_t *mat,
    int8_t w_match, int8_t w_mismatch, int numThreads, int m)
{
    bwamem3_simd_init();
    IBandedPairWiseSW *raw;
    switch (g_tier) {
      case BWAMEM3_TIER_AVX512BW:
        raw = make_bsw_kernel_m_avx512bw(o_del, e_del, o_ins, e_ins, zdrop, end_bonus,
                                         mat, w_match, w_mismatch, numThreads, m);
        if (bwa3_bsw_small_narrow_enabled())
            raw = new BswSmallNarrow(
                raw,
                [=](BswScratch scratch) {
                    return make_bsw_kernel_m_scratch_avx2(o_del, e_del, o_ins, e_ins, zdrop,
                                                          end_bonus, mat, w_match, w_mismatch,
                                                          numThreads, m, scratch.base,
                                                          scratch.bytes);
                },
                kBswNarrowMax8, kBswNarrowMax16);
        break;
      case BWAMEM3_TIER_AVX2:
        raw = make_bsw_kernel_m_avx2(o_del, e_del, o_ins, e_ins, zdrop, end_bonus,
                                     mat, w_match, w_mismatch, numThreads, m); break;
      case BWAMEM3_TIER_AVX:
        raw = make_bsw_kernel_m_avx(o_del, e_del, o_ins, e_ins, zdrop, end_bonus,
                                    mat, w_match, w_mismatch, numThreads, m); break;
      case BWAMEM3_TIER_SSE42:
        raw = make_bsw_kernel_m_sse42(o_del, e_del, o_ins, e_ins, zdrop, end_bonus,
                                      mat, w_match, w_mismatch, numThreads, m); break;
      case BWAMEM3_TIER_SSE41:
      default:
        raw = make_bsw_kernel_m_sse41(o_del, e_del, o_ins, e_ins, zdrop, end_bonus,
                                      mat, w_match, w_mismatch, numThreads, m); break;
    }
    return std::unique_ptr<IBandedPairWiseSW>(raw);
}

/* KswvSmallNarrow (kswv_small_narrow.h): the AVX-512BW tier's kswv, with calls that fit one AVX2
 * lane group sent to the AVX2 kernel; BWA3_RESCUE_KSWV_NARROW=0 keeps every call on the AVX-512BW
 * kernel (bwa3_kswv_small_narrow_enabled). */

/* Mat-aware factory (issue 173): routes through the per-tier _mat overloads so
 * the chosen tier's concrete kswv runs freed-cell detection in its ctor. */
std::unique_ptr<Ikswv> make_kswv(
    int o_del, int e_del, int o_ins, int e_ins,
    int8_t w_match, int8_t w_mismatch,
    int numThreads, int32_t maxRefLen, int32_t maxQerLen,
    const int8_t *mat25, bool meth_cpg)
{
    bwamem3_simd_init();
    Ikswv *raw;
    switch (g_tier) {
      case BWAMEM3_TIER_AVX512BW:
    {
        if (!bwa3_kswv_small_narrow_enabled()) {
            raw = make_kswv_kernel_avx512bw_mat(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                                                numThreads, maxRefLen, maxQerLen, mat25, meth_cpg);
            break;
        }
        /* The AVX2 kernel is built on the first call small enough for it (KswvSmallNarrow). mat25
         * is copied into the factory: the caller's matrix need not outlive this call. Under
         * meth_cpg it is the 7-code matrix (stride KSWV_NARROW_MAT_M = METH_M, meth_model.h), so
         * the whole 7x7 is copied: a 5x5 copy would hand the narrow kernel's cpg check bytes past
         * the end of the copy. */
        std::array<int8_t, KSWV_NARROW_MAT_M * KSWV_NARROW_MAT_M> m{};
        const bool has_m = mat25 != nullptr;
        if (has_m) memcpy(m.data(), mat25, meth_cpg ? m.size() : 5 * 5);
        raw = new KswvSmallNarrow(
            make_kswv_kernel_avx512bw_mat(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                                          numThreads, maxRefLen, maxQerLen, mat25, meth_cpg),
            [=]() {
                return make_kswv_kernel_avx2_mat(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                                                 numThreads, maxRefLen, maxQerLen,
                                                 has_m ? m.data() : nullptr, meth_cpg);
            },
            KswvSmallNarrow::gaps16_fit(o_del, e_del, o_ins, e_ins));
        break;
    }
      case BWAMEM3_TIER_AVX2:
        raw = make_kswv_kernel_avx2_mat(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                                        numThreads, maxRefLen, maxQerLen, mat25, meth_cpg); break;
      case BWAMEM3_TIER_AVX:
        raw = make_kswv_kernel_avx_mat(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                                       numThreads, maxRefLen, maxQerLen, mat25, meth_cpg); break;
      case BWAMEM3_TIER_SSE42:
        raw = make_kswv_kernel_sse42_mat(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                                         numThreads, maxRefLen, maxQerLen, mat25, meth_cpg); break;
      case BWAMEM3_TIER_SSE41:
      default:
        raw = make_kswv_kernel_sse41_mat(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                                         numThreads, maxRefLen, maxQerLen, mat25, meth_cpg); break;
    }
    return std::unique_ptr<Ikswv>(raw);
}

/* 9-arg factory: delegates to the mat-aware path with mat25 == nullptr, which
 * reproduces the original symmetric-kernel behavior exactly. */
std::unique_ptr<Ikswv> make_kswv(
    int o_del, int e_del, int o_ins, int e_ins,
    int8_t w_match, int8_t w_mismatch,
    int numThreads, int32_t maxRefLen, int32_t maxQerLen)
{
    return make_kswv(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                     numThreads, maxRefLen, maxQerLen, nullptr);
}

#else  /* arm64 / scalar fallback */

std::unique_ptr<IBandedPairWiseSW> make_banded_pair_wise_sw(
    int o_del, int e_del, int o_ins, int e_ins, int zdrop,
    int end_bonus, const int8_t *mat,
    int8_t w_match, int8_t w_mismatch, int numThreads, int m)
{
    return std::unique_ptr<IBandedPairWiseSW>(
        new BandedPairWiseSW(o_del, e_del, o_ins, e_ins, zdrop, end_bonus,
                             mat, w_match, w_mismatch, numThreads, m));
}

/* Mat-aware factory (issue 173): single unsuffixed arm64 kswv, constructed via
 * the mat-aware ctor so freed-cell detection runs. */
std::unique_ptr<Ikswv> make_kswv(
    int o_del, int e_del, int o_ins, int e_ins,
    int8_t w_match, int8_t w_mismatch,
    int numThreads, int32_t maxRefLen, int32_t maxQerLen,
    const int8_t *mat25, bool meth_cpg)
{
    return std::unique_ptr<Ikswv>(
        new kswv(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                 numThreads, maxRefLen, maxQerLen, mat25, meth_cpg));
}

/* 9-arg factory: delegates with mat25 == nullptr (original behavior). */
std::unique_ptr<Ikswv> make_kswv(
    int o_del, int e_del, int o_ins, int e_ins,
    int8_t w_match, int8_t w_mismatch,
    int numThreads, int32_t maxRefLen, int32_t maxQerLen)
{
    return make_kswv(o_del, e_del, o_ins, e_ins, w_match, w_mismatch,
                     numThreads, maxRefLen, maxQerLen, nullptr);
}

#endif  /* x86 vs arm64 factory dispatch */

/* ── ksw C-linkage dispatch wrappers ────────────────────────────────────
 *
 * ksw.cpp's free functions are SIMD-bearing and get per-tier mangled by
 * kernel_dispatch.h. Non-kernel TUs (bwa.cpp, bwamem.cpp, bwamem_pair.cpp)
 * call the unmangled names, so we provide thin wrappers here that pick
 * the right mangled symbol at runtime via a switch on g_tier.
 *
 * On arm64 the unmangled symbol IS the only build, so the wrappers just
 * call through directly.
 */

#if defined(__x86_64__) || defined(__i386__)

/* Forward-declare the per-tier mangled symbols. Each kernel TU compile
 * with KERNEL_VARIANT=_avx2 etc. will define exactly one of each set. */

#define BWAMEM3_DECLARE_KSW_TIER(suffix)                                              \
extern "C" int ksw_extend2##suffix(int qlen, const uint8_t *query, int tlen,          \
    const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del,            \
    int o_ins, int e_ins, int w, int end_bonus, int zdrop, int h0,                    \
    int *qle, int *tle, int *gtle, int *gscore, int *max_off);                        \
extern "C" int ksw_extend##suffix(int qlen, const uint8_t *query, int tlen,           \
    const uint8_t *target, int m, const int8_t *mat, int gapo, int gape,              \
    int w, int end_bonus, int zdrop, int h0, int *qle, int *tle,                      \
    int *gtle, int *gscore, int *max_off);                                            \
extern "C" int ksw_global2##suffix(int qlen, const uint8_t *query, int tlen,          \
    const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del,            \
    int o_ins, int e_ins, int w, int *n_cigar, uint32_t **cigar);                     \
extern "C" int ksw_global2_scalar_ref##suffix(int qlen, const uint8_t *query,         \
    int tlen, const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del,  \
    int o_ins, int e_ins, int w, int *n_cigar, uint32_t **cigar);                     \
extern "C" int ksw_global2_scalar_tuned##suffix(int qlen, const uint8_t *query,       \
    int tlen, const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del,  \
    int o_ins, int e_ins, int w, int *n_cigar, uint32_t **cigar);                     \
extern "C" unsigned long ksw_g2_wave_exec_count##suffix(void);                        \
extern "C" unsigned long ksw_g2_wave16_exec_count##suffix(void);                      \
extern "C" int ksw_g2_wave16_wmin##suffix(void);                                      \
extern "C" int ksw_g2_wave_wmin##suffix(void);                                        \
extern "C" unsigned long ksw_g2_wave_zr_capacity##suffix(void);                       \
extern "C" void ksw_g2_wave_set_zr_poison##suffix(int byte);                          \
extern "C" int ksw_global##suffix(int qlen, const uint8_t *query, int tlen,           \
    const uint8_t *target, int m, const int8_t *mat, int gapo, int gape,              \
    int w, int *n_cigar, uint32_t **cigar);                                           \
extern "C" kswr_t ksw_align2##suffix(int qlen, uint8_t *query, int tlen,              \
    uint8_t *target, int m, const int8_t *mat, int o_del, int e_del,                  \
    int o_ins, int e_ins, int xtra, kswq_t **qry);                                    \
extern "C" kswr_t ksw_align##suffix(int qlen, uint8_t *query, int tlen,               \
    uint8_t *target, int m, const int8_t *mat, int gapo, int gape, int xtra,          \
    kswq_t **qry);

BWAMEM3_DECLARE_KSW_TIER(_sse41)
BWAMEM3_DECLARE_KSW_TIER(_sse42)
BWAMEM3_DECLARE_KSW_TIER(_avx)
BWAMEM3_DECLARE_KSW_TIER(_avx2)
BWAMEM3_DECLARE_KSW_TIER(_avx512bw)
#undef BWAMEM3_DECLARE_KSW_TIER

/* Helper macro to pick a tier-specific symbol based on g_tier. */
#define KSW_DISPATCH_CALL(name, ...) \
    do { \
        switch (g_tier) { \
          case BWAMEM3_TIER_AVX512BW: return name##_avx512bw(__VA_ARGS__); \
          case BWAMEM3_TIER_AVX2:     return name##_avx2(__VA_ARGS__); \
          case BWAMEM3_TIER_AVX:      return name##_avx(__VA_ARGS__); \
          case BWAMEM3_TIER_SSE42:    return name##_sse42(__VA_ARGS__); \
          default:                    return name##_sse41(__VA_ARGS__); \
        } \
    } while(0)

extern "C" int ksw_extend2(int qlen, const uint8_t *query, int tlen,
    const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del,
    int o_ins, int e_ins, int w, int end_bonus, int zdrop, int h0,
    int *qle, int *tle, int *gtle, int *gscore, int *max_off) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_extend2, qlen, query, tlen, target, m, mat, o_del, e_del,
                      o_ins, e_ins, w, end_bonus, zdrop, h0, qle, tle, gtle, gscore, max_off);
}

extern "C" int ksw_extend(int qlen, const uint8_t *query, int tlen,
    const uint8_t *target, int m, const int8_t *mat, int gapo, int gape,
    int w, int end_bonus, int zdrop, int h0, int *qle, int *tle,
    int *gtle, int *gscore, int *max_off) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_extend, qlen, query, tlen, target, m, mat, gapo, gape, w,
                      end_bonus, zdrop, h0, qle, tle, gtle, gscore, max_off);
}

extern "C" int ksw_global2(int qlen, const uint8_t *query, int tlen,
    const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del,
    int o_ins, int e_ins, int w, int *n_cigar, uint32_t **cigar) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_global2, qlen, query, tlen, target, m, mat, o_del, e_del,
                      o_ins, e_ins, w, n_cigar, cigar);
}

/* Test-only: routes to the current tier's scalar reference, the oracle the
 * wavefront kernels and the tuned scalar behind ksw_global2 are gated against.
 * Lets the byte-identity unit tests call it for the same (input, w) the
 * production path takes. Not used on any production path. */
extern "C" int ksw_global2_scalar_ref(int qlen, const uint8_t *query, int tlen,
    const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del,
    int o_ins, int e_ins, int w, int *n_cigar, uint32_t **cigar) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_global2_scalar_ref, qlen, query, tlen, target, m, mat, o_del, e_del,
                      o_ins, e_ins, w, n_cigar, cigar);
}

/* Test-only: routes to the current tier's tuned scalar ksw_global2 path, so the
 * scalar unit test can gate it at any band width. Not used on any production
 * path. */
extern "C" int ksw_global2_scalar_tuned(int qlen, const uint8_t *query, int tlen,
    const uint8_t *target, int m, const int8_t *mat, int o_del, int e_del,
    int o_ins, int e_ins, int w, int *n_cigar, uint32_t **cigar) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_global2_scalar_tuned, qlen, query, tlen, target, m, mat, o_del, e_del,
                      o_ins, e_ins, w, n_cigar, cigar);
}

/* Test-only: wavefront-exec counters for the active tier (see ksw.cpp). The
 * int16 variant counts only int16-kernel entries. */
extern "C" unsigned long ksw_g2_wave_exec_count(void) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_g2_wave_exec_count);
}

extern "C" unsigned long ksw_g2_wave16_exec_count(void) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_g2_wave16_exec_count);
}

/* Test-only: the wavefront width crossovers the active tier was compiled with
 * (see ksw.cpp); 0 where the tier has no such kernel. */
extern "C" int ksw_g2_wave16_wmin(void) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_g2_wave16_wmin);
}

extern "C" int ksw_g2_wave_wmin(void) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_g2_wave_wmin);
}

/* Test-only: retained zr capacity for the active tier (see ksw.cpp). */
extern "C" unsigned long ksw_g2_wave_zr_capacity(void) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_g2_wave_zr_capacity);
}

/* Test-only: poison the active tier's direction-byte store (see ksw.cpp). */
extern "C" void ksw_g2_wave_set_zr_poison(int byte) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_g2_wave_set_zr_poison, byte);
}

extern "C" int ksw_global(int qlen, const uint8_t *query, int tlen,
    const uint8_t *target, int m, const int8_t *mat, int gapo, int gape,
    int w, int *n_cigar, uint32_t **cigar) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_global, qlen, query, tlen, target, m, mat, gapo, gape, w,
                      n_cigar, cigar);
}

extern "C" kswr_t ksw_align2(int qlen, uint8_t *query, int tlen,
    uint8_t *target, int m, const int8_t *mat, int o_del, int e_del,
    int o_ins, int e_ins, int xtra, kswq_t **qry) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_align2, qlen, query, tlen, target, m, mat, o_del, e_del,
                      o_ins, e_ins, xtra, qry);
}

extern "C" kswr_t ksw_align(int qlen, uint8_t *query, int tlen,
    uint8_t *target, int m, const int8_t *mat, int gapo, int gape, int xtra,
    kswq_t **qry) {
    bwamem3_simd_init();
    KSW_DISPATCH_CALL(ksw_align, qlen, query, tlen, target, m, mat, gapo, gape, xtra, qry);
}

#endif  /* x86 ksw dispatch wrappers */

/* ── sam_encode C-linkage dispatch wrappers ─────────────────────────────────
 *
 * sam_encode.cpp's three functions are compiled per-tier on x86 so the
 * compiler can emit VEX/EVEX-encoded SIMD where available. Non-kernel TUs
 * (bwamem.cpp) call the unmangled names; these wrappers resolve those calls
 * to the right tier-mangled body at runtime.
 *
 * On arm64 there is only one build (unmangled NEON/scalar), so the wrappers
 * are not needed — bwamem.cpp resolves directly to the body in sam_encode.o.
 */

#if defined(__x86_64__) || defined(__i386__)

#define BWAMEM3_DECLARE_SAM_ENCODE_TIER(suffix)                                        \
extern "C" void sam_encode_seq_fwd##suffix(char *dst, const uint8_t *src, int n);      \
extern "C" void sam_encode_seq_rev##suffix(char *dst, const uint8_t *src, int n);      \
extern "C" void sam_encode_qual_rev##suffix(char *dst, const char *src, int n);

BWAMEM3_DECLARE_SAM_ENCODE_TIER(_sse41)
BWAMEM3_DECLARE_SAM_ENCODE_TIER(_sse42)
BWAMEM3_DECLARE_SAM_ENCODE_TIER(_avx)
BWAMEM3_DECLARE_SAM_ENCODE_TIER(_avx2)
BWAMEM3_DECLARE_SAM_ENCODE_TIER(_avx512bw)
#undef BWAMEM3_DECLARE_SAM_ENCODE_TIER

#define SAM_ENCODE_DISPATCH_VOID(name, ...) \
    do { \
        switch (g_tier) { \
          case BWAMEM3_TIER_AVX512BW: name##_avx512bw(__VA_ARGS__); return; \
          case BWAMEM3_TIER_AVX2:     name##_avx2(__VA_ARGS__);     return; \
          case BWAMEM3_TIER_AVX:      name##_avx(__VA_ARGS__);      return; \
          case BWAMEM3_TIER_SSE42:    name##_sse42(__VA_ARGS__);    return; \
          default:                    name##_sse41(__VA_ARGS__);    return; \
        } \
    } while(0)

extern "C" void sam_encode_seq_fwd(char *dst, const uint8_t *src, int n) {
    bwamem3_simd_init();
    SAM_ENCODE_DISPATCH_VOID(sam_encode_seq_fwd, dst, src, n);
}

extern "C" void sam_encode_seq_rev(char *dst, const uint8_t *src, int n) {
    bwamem3_simd_init();
    SAM_ENCODE_DISPATCH_VOID(sam_encode_seq_rev, dst, src, n);
}

extern "C" void sam_encode_qual_rev(char *dst, const char *src, int n) {
    bwamem3_simd_init();
    SAM_ENCODE_DISPATCH_VOID(sam_encode_qual_rev, dst, src, n);
}

#endif  /* x86 sam_encode dispatch wrappers */

/* ---- x86 CPU identity (see simd_dispatch.h) --------------------------------- */

extern "C" int bwa3_x86_vendor_is_amd(uint32_t ebx, uint32_t ecx, uint32_t edx)
{
    /* "Auth" "enti" "cAMD" as little-endian 32-bit words in EBX, EDX, ECX. */
    return ebx == 0x68747541u && edx == 0x69746e65u && ecx == 0x444d4163u;
}

extern "C" int bwa3_x86_vendor_is_intel(uint32_t ebx, uint32_t ecx, uint32_t edx)
{
    /* "Genu" "ineI" "ntel" as little-endian 32-bit words in EBX, EDX, ECX. */
    return ebx == 0x756e6547u && edx == 0x49656e69u && ecx == 0x6c65746eu;
}

extern "C" uint32_t bwa3_x86_cpu_family(uint32_t leaf1_eax)
{
    const uint32_t base = (leaf1_eax >> 8) & 0xfu;
    const uint32_t ext  = (leaf1_eax >> 20) & 0xffu;
    return base == 0xfu ? base + ext : base;
}

extern "C" uint32_t bwa3_x86_cpu_model(uint32_t leaf1_eax)
{
    const uint32_t base_family = (leaf1_eax >> 8) & 0xfu;
    const uint32_t base  = (leaf1_eax >> 4) & 0xfu;
    const uint32_t ext   = (leaf1_eax >> 16) & 0xfu;
    return (base_family == 0x6u || base_family == 0xfu) ? (base | (ext << 4)) : base;
}

/* The host's CPUID vendor, family and model, read once (thread-safe) for both
 * accessors below, so the vendor lives behind one cache. All zero on a non-x86
 * build or without <cpuid.h>. */
namespace {
struct HostCpu { int is_amd, is_intel; uint32_t family, model; };
const HostCpu &host_cpu_cached()
{
    static HostCpu h = {0, 0, 0, 0};
#ifdef BWA3_HAVE_CPUID_H
    static std::once_flag once;
    std::call_once(once, [] {
        unsigned int a = 0, b = 0, c = 0, d = 0;
        if (!__get_cpuid(0, &a, &b, &c, &d)) return;
        h.is_amd   = bwa3_x86_vendor_is_amd(b, c, d);
        h.is_intel = bwa3_x86_vendor_is_intel(b, c, d);
        if (__get_cpuid(1, &a, &b, &c, &d)) {
            h.family = bwa3_x86_cpu_family(a);
            h.model  = bwa3_x86_cpu_model(a);
        }
    });
#endif
    return h;
}
} // namespace

extern "C" void bwa3_host_cpu_identity(int *is_amd, uint32_t *family, uint32_t *model)
{
    const HostCpu &h = host_cpu_cached();
    *is_amd = h.is_amd;
    *family = h.family;
    *model  = h.model;
}

extern "C" int bwa3_host_cpu_is_intel(void)
{
    return host_cpu_cached().is_intel;
}

extern "C" int bwa3_cpu_is_zen3(int is_amd, uint32_t family, uint32_t model)
{
    if (!is_amd || family != 0x19u) return 0;
    return model <= 0x0fu || (model >= 0x20u && model <= 0x5fu);
}

extern "C" int bwa3_kswv_avx2_rowpair_default(int is_amd, int64_t l_pac)
{
    return is_amd != 0 || l_pac >= KSWV_AVX2_ROWPAIR_INTEL_MIN_LPAC;
}

static std::atomic<int64_t> g_kswv_ref_len{0};

extern "C" void bwa3_kswv_set_ref_len(int64_t l_pac)
{
    g_kswv_ref_len.store(l_pac, std::memory_order_relaxed);
}

extern "C" int bwa3_kswv_avx2_rowpair_host_default(void)
{
    return bwa3_kswv_avx2_rowpair_default(host_cpu_cached().is_amd,
                                          g_kswv_ref_len.load(std::memory_order_relaxed));
}

extern "C" int bwa3_kswv_avx512_addc_default(int is_amd, uint32_t family, uint32_t model)
{
    return bwa3_cpu_is_amd_zen4(is_amd, family, model) || bwa3_cpu_is_amd_zen5(is_amd, family, model);
}

#if defined(__x86_64__) || defined(__i386__)

extern "C" int bwa3_kswv_avx512_addc_resolve(const char *env, int host_default)
{
    const int pin = bwa3_env_pin01_parse(env);
    return pin >= 0 ? pin : host_default != 0;
}

extern "C" int bwa3_kswv_avx512_addc_host_default(void)
{
    static const int on = [] {
        int is_amd = 0;
        uint32_t family = 0, model = 0;
        bwa3_host_cpu_identity(&is_amd, &family, &model);
        return bwa3_kswv_avx512_addc_default(is_amd, family, model);
    }();
    return on;
}
#endif

extern "C" int bwa3_cpu_splits_512(int is_amd, uint32_t family)
{
    return is_amd && family == 0x19u;
}

extern "C" int bwa3_bsw_small_narrow_parse_env(const char *env)
{
    return bwa3_env_pin01_parse(env);
}

extern "C" int bwa3_kswv_small_narrow_enabled(void)
{
    static const int on = rescue_env_toggle(rescue_env_raw("BWA3_RESCUE_KSWV_NARROW"), 1);
    return on;
}

extern "C" int bwa3_bsw_small_narrow_enabled(void)
{
    static const int on = [] {
        const char *env = getenv("BWA3_BSW_SMALL_NARROW");
        const int pinned = bwa3_bsw_small_narrow_parse_env(env);
        if (pinned >= 0) return pinned;
        if (pinned == -2)
            fprintf(stderr, "[W::bwa-mem3] ignoring BWA3_BSW_SMALL_NARROW=%s (expected 0 or 1)\n",
                    env);
        int is_amd = 0;
        uint32_t family = 0, model = 0;
        bwa3_host_cpu_identity(&is_amd, &family, &model);
        return bwa3_cpu_splits_512(is_amd, family);
    }();
    return on;
}
