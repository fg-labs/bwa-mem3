// src/simd_dispatch.h
#ifndef BWAMEM3_SIMD_DISPATCH_H
#define BWAMEM3_SIMD_DISPATCH_H

#include <stdio.h>          /* for FILE * in bwamem3_print_version_simd */
#include <stddef.h>         /* for size_t in bwamem3_format_host_floor_error */
#include <stdint.h>         /* for uint32_t in the x86 CPU identity helpers */
#include <string.h>         /* for strcmp in bwamem3_parse_tier_name */
#include <stdlib.h>         /* for getenv in bwamem3_x86_avx2_usable */

#ifdef __cplusplus
extern "C" {
#endif

/* SIMD tier enum. Higher numeric values are strictly more capable: any
 * code path that runs at tier T also runs at tier > T. The dispatcher
 * uses this ordering for the BWAMEM3_FORCE_TIER downgrade check. */
enum bwamem3_tier {
    BWAMEM3_TIER_NONE     = 0,   /* scalar-only fallback */
    BWAMEM3_TIER_SSE41    = 1,
    BWAMEM3_TIER_SSE42    = 2,
    BWAMEM3_TIER_AVX      = 3,
    BWAMEM3_TIER_AVX2     = 4,
    BWAMEM3_TIER_AVX512BW = 5,
    BWAMEM3_TIER_NEON     = 6    /* arm64; not ordered against x86 tiers */
};

/* A tier name as BWAMEM3_FORCE_TIER spells it: "avx512bw", "avx2", "avx", "sse42" or "sse4.2",
 * "sse41" or "sse4.1", "neon" or "scalar"; -1 for NULL, empty or any other string. Inline so that
 * header-only code (rescue_prune_x86.h) reads the variable exactly as bwamem3_simd_init does. */
static inline int bwamem3_parse_tier_name(const char *name)
{
    if (name == NULL || name[0] == '\0') return -1;
    if (!strcmp(name, "avx512bw")) return BWAMEM3_TIER_AVX512BW;
    if (!strcmp(name, "avx2"))     return BWAMEM3_TIER_AVX2;
    if (!strcmp(name, "avx"))      return BWAMEM3_TIER_AVX;
    if (!strcmp(name, "sse42"))    return BWAMEM3_TIER_SSE42;
    if (!strcmp(name, "sse4.2"))   return BWAMEM3_TIER_SSE42;
    if (!strcmp(name, "sse41"))    return BWAMEM3_TIER_SSE41;
    if (!strcmp(name, "sse4.1"))   return BWAMEM3_TIER_SSE41;
    if (!strcmp(name, "neon"))     return BWAMEM3_TIER_NEON;
    if (!strcmp(name, "scalar"))   return BWAMEM3_TIER_NONE;
    return -1;
}

#if defined(__x86_64__) || defined(__i386__)
/* The gate for target("avx2") code in a TU compiled below AVX2 (the sse4.1 libbwa that `make test`
 * links; shipped x86 builds compile at AVX2 or above and have no such TU): nonzero when CPUID
 * reports AVX2 and BWAMEM3_FORCE_TIER, parsed by bwamem3_parse_tier_name, does not name a tier
 * below AVX2, so a forced lower tier runs the scalar form, as a CPU of that tier would. "neon" and
 * unknown names do not lower an x86 run. It checks only the AVX2 bit and that variable, not the
 * dispatcher's full ranking (whose AVX2 tier also needs BMI1/BMI2/LZCNT/MOVBE/POPCNT, and which
 * honours BWAMEM3_TESTING_HOST_TIER): enough for code that needs AVX2 alone. Callers cache it: the
 * environment is read per call. */
static inline int bwamem3_x86_avx2_usable(void)
{
    const int forced = bwamem3_parse_tier_name(getenv("BWAMEM3_FORCE_TIER"));
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") && !(forced >= 0 && forced < BWAMEM3_TIER_AVX2);
}
#endif

/* Initialize the SIMD dispatcher. Idempotent; safe to call multiple times.
 * Must be called before any kernel factory (make_banded_pair_wise_sw,
 * make_kswv) or sam_encode_* function-pointer call.
 *
 * Thread-safety: the implementation uses std::call_once, so concurrent calls
 * from multiple threads are safe and at most one thread runs the body. The
 * dispatch wrappers in simd_dispatch.cpp also defensively call this on first
 * use, so worker threads that race ahead of main() are still correct. The
 * intended usage pattern is still to call this once from the main thread
 * before spawning workers, to keep startup-time error messages (FORCE_TIER
 * warnings, debug-tier banner) on the main thread.
 */
void bwamem3_simd_init(void);

/* Returns the active tier. Valid only after bwamem3_simd_init() has run; if
 * called before init, returns BWAMEM3_TIER_NONE. */
int bwamem3_simd_tier(void);

/* Returns a stable string for a tier value: "sse41", "sse42", "avx",
 * "avx2", "avx512bw", "neon", "scalar", or "unknown". */
const char *bwamem3_simd_tier_name(int tier);

/* Pure comparison helper: returns 1 if host_tier can run a binary built
 * at build_tier, 0 otherwise. Handles NEON/x86 family orthogonality
 * defensively. Declared in the header so unit tests don't need to
 * forward-declare it (which would let signature drift go undetected). */
int bwamem3_check_host_floor(int host_tier, int build_tier);

/* Pure helpers: rank a set of x86 CPU features (each 0 or 1) as a tier.
 * bwamem3_x86_floor_tier is what the host-floor precheck compares against the
 * build tier: the non-kernel code of an avx512bw build needs AVX-512 F and BW
 * only, so VL and DQ are ignored. bwamem3_x86_kernel_tier is the tier the
 * kernels dispatch to: the avx512bw kernels are also built with VL and DQ, so
 * that tier needs AVX-512BW, VL and DQ, and a host missing VL or DQ gets the
 * avx2 kernels. Below avx512bw both return the highest of avx2, avx, sse42 and
 * sse41 present, or BWAMEM3_TIER_NONE. Defined on every architecture. */
int bwamem3_x86_floor_tier(int avx512bw, int avx512vl, int avx512dq,
                           int avx2, int avx, int sse42, int sse41);
int bwamem3_x86_kernel_tier(int avx512bw, int avx512vl, int avx512dq,
                            int avx2, int avx, int sse42, int sse41);

/* Pure formatter: writes the host-floor refusal message into a caller-
 * provided buffer. Returns the byte count written (excluding terminator),
 * or -1 on truncation/null-buffer. Buffer is NUL-terminated within its
 * bounds when buf != NULL && bufsz > 0. */
int bwamem3_format_host_floor_error(char *buf, size_t bufsz,
                                    int host_tier, int build_tier);

/* Pure formatter: the refusal for an x86 host that reports AVX2 but hides one
 * of BMI1/BMI2/LZCNT/MOVBE/POPCNT, which the avx2 and avx512bw floors also use
 * (used in place of bwamem3_format_host_floor_error on such a host). Same
 * buffer contract. */
int bwamem3_format_scalar_ext_error(char *buf, size_t bufsz, int build_tier);

/* Returns 1 if the running host can execute this binary's compiled-in
 * instructions, 0 otherwise. Reads the raw host capability (independent
 * of BWAMEM3_FORCE_TIER) so the query reflects the SIGILL risk for the
 * compiler-emitted non-kernel TU instructions, not the kernel dispatch
 * tier. Calls bwamem3_simd_init() to populate the cache. Pure query —
 * never exits. Used by the version subcommand to print a warning. */
int bwamem3_host_meets_floor(void);

/* Refuses to run if the host doesn't meet the build's floor: writes a clear
 * error to stderr and calls exit(2). On success, returns. Called from
 * main() after the early -h/--help/version short-circuits so diagnostic
 * commands (`bwa-mem3 version`, `bwa-mem3 <cmd> --help`) remain usable
 * on too-old hosts. */
void bwamem3_enforce_host_floor(void);

/* Pure helper: the parenthetical of the x86 `SIMD floor:` line for a build tier,
 * the oldest CPU family that floor runs on ("Haswell 2013+" for avx2,
 * "Skylake-X 2017+" for avx512bw, ...); "scalar" for any other value. */
const char *bwamem3_simd_floor_label(int build_tier);

/* Prints the SIMD floor / runtime / optional warning banner to the given
 * stream. Calls bwamem3_simd_init() to ensure tiers are populated. Two
 * lines unconditionally (floor + runtime); a third warning line iff
 * bwamem3_host_meets_floor() returns 0. Never exits. */
void bwamem3_print_version_simd(FILE *f);

/* ---- x86 CPU identity ---------------------------------------------------------
 *
 * Vendor, display family and display model, read with CPUID for host-tuned
 * scheduling defaults (lockstep_width.h). The decode helpers are pure so they are
 * unit-testable with injected register values; bwa3_host_cpu_identity is the
 * only one that executes CPUID. */

/* Nonzero iff CPUID leaf 0's vendor registers spell "AuthenticAMD". The vendor
 * string is laid out EBX, EDX, ECX ("Auth" "enti" "cAMD"), so the arguments are
 * the raw registers in their natural order and a swapped ECX/EDX is rejected. */
int bwa3_x86_vendor_is_amd(uint32_t ebx, uint32_t ecx, uint32_t edx);

/* Nonzero iff CPUID leaf 0's vendor registers spell "GenuineIntel" ("Genu"
 * "ineI" "ntel" in EBX, EDX, ECX); arguments as bwa3_x86_vendor_is_amd. */
int bwa3_x86_vendor_is_intel(uint32_t ebx, uint32_t ecx, uint32_t edx);

/* Display family from CPUID leaf 1 EAX: the base family (bits 11:8), plus the
 * extended family (bits 27:20) when the base family is 0xF. */
uint32_t bwa3_x86_cpu_family(uint32_t leaf1_eax);

/* Display model from CPUID leaf 1 EAX: the base model (bits 7:4), with the
 * extended model (bits 19:16) as its high nibble when the base family is 0x6 or
 * 0xF (the rule both the AMD and Intel manuals give; AMD uses only 0xF). */
uint32_t bwa3_x86_cpu_model(uint32_t leaf1_eax);

/* This host's CPU identity, read once with CPUID and cached (thread-safe).
 * *is_amd is nonzero for an "AuthenticAMD" vendor; *family / *model are the
 * display family and model. A non-x86 build (or a compiler without <cpuid.h>)
 * reports 0 / 0 / 0. */
void bwa3_host_cpu_identity(int *is_amd, uint32_t *family, uint32_t *model);

/* Nonzero iff this host's CPUID vendor is "GenuineIntel", from the same once-read
 * cache as bwa3_host_cpu_identity. 0 on a non-x86 build or without <cpuid.h>. */
int bwa3_host_cpu_is_intel(void);

/* Nonzero for known AMD Zen 3 identities: family 0x19, models 0x00-0x0F or
 * 0x20-0x5F. Other models, including unrecognized ones, return zero. Zen 3 and
 * Zen 4 share the family, so the model tells them apart. Pure for unit tests. */
int bwa3_cpu_is_zen3(int is_amd, uint32_t family, uint32_t model);

/* Nonzero iff an AMD family 1Ah display model is Zen 5. Ranges from the Linux
 * kernel's Zen generation table (bsp_init_amd, arch/x86/kernel/cpu/amd.c):
 * 00h-2Fh, 40h-4Fh, 60h-7Fh, D0h-D7h. The Zen 6 ranges (50h-5Fh, 80h-AFh,
 * C0h-CFh, D8h-EFh) and unlisted models return 0. Defined in lockstep_width.cpp. */
int bwa3_amd_family_1ah_model_is_zen5(uint32_t model);

/* Nonzero iff the identity is AMD Zen 5: AMD vendor, display family 1Ah, and a
 * Zen 5 model. Pure, so it is unit-testable. Defined in lockstep_width.cpp. */
int bwa3_cpu_is_amd_zen5(int is_amd, uint32_t family, uint32_t model);

/* Nonzero iff the identity is AMD Zen 4: AMD vendor, display family 19h, and a
 * Zen 4 model (the Linux kernel's Zen generation table, bsp_init_amd: 10h-1Fh,
 * 60h-AFh; the family's other models are Zen 3, bwa3_cpu_is_zen3). Pure and
 * inline, so header-only code (rescue_prune_x86.h) can use it. */
static inline int bwa3_cpu_is_amd_zen4(int is_amd, uint32_t family, uint32_t model)
{
    return is_amd && family == 0x19u
        && ((model >= 0x10u && model <= 0x1fu) || (model >= 0x60u && model <= 0xafu));
}

/* Nonzero iff the identity is Intel Sapphire Rapids: Intel vendor, display
 * family 6, model 8Fh. Pure and inline, as bwa3_cpu_is_amd_zen4. */
static inline int bwa3_cpu_is_intel_sapphire_rapids(int is_intel, uint32_t family, uint32_t model)
{
    return is_intel && family == 6u && model == 0x8fu;
}

/* ---- x86 rescue filter 512-bit stages host default (BWA3_RESCUE_PRUNE_WIDE) ---
 *
 * Which 512-bit form of the x86 rescue filter's stages (rescue_prune_x86.h,
 * x86_wide_mode) a host that can run them takes by default, scoped to the models
 * the filter was measured on: BWA3_WIDE512_GATHER (hit-row scan, first and later
 * layers at 512 bits, gathered) on Intel Sapphire Rapids; BWA3_WIDE512_ROWWISE
 * (hit-row scan and first layer at 512 bits, its entries looked up row by row,
 * as gathers cost more than they save there) on AMD Zen 4; BWA3_WIDE512_NONE
 * (the 256-bit stages only) on every other host, Zen 5, Ice Lake, Rocket Lake,
 * Emerald and Granite Rapids included. BWA3_RESCUE_PRUNE_WIDE overrides it on any
 * host. Output is identical either way. Pure and inline, as bwa3_cpu_is_amd_zen4. */
enum { BWA3_WIDE512_NONE = 0, BWA3_WIDE512_ROWWISE = 1, BWA3_WIDE512_GATHER = 2 };
static inline int bwa3_rescue_prune_wide512_default(int is_amd, int is_intel,
                                                    uint32_t family, uint32_t model)
{
    if (bwa3_cpu_is_intel_sapphire_rapids(is_intel, family, model)) return BWA3_WIDE512_GATHER;
    if (bwa3_cpu_is_amd_zen4(is_amd, family, model)) return BWA3_WIDE512_ROWWISE;
    return BWA3_WIDE512_NONE;
}

/* ---- AVX2 u8 kswv two-row sweep host default ----------------------------------
 *
 * The AVX2 u8 rescue kernel's two-row sweep (BWA3_RESCUE_ROWPAIR) is a measured
 * win on AMD (Zen 3 natively, Zen 4 on the AVX2 tier). On Intel it wins on
 * whole-genome references (hg38 paired-end) but costs some small-reference
 * workloads (chr21), so there it defaults on only for a reference of at least
 * KSWV_AVX2_ROWPAIR_INTEL_MIN_LPAC bases (100 Mbp: measured a win from chr1, 249 Mbp, up to
 * hg38 and a loss on chr21, 47 Mbp). Output is identical either way; only the
 * time differs. NEON and the AVX-512BW kernel are not affected; at the AVX-512BW
 * tier the small calls KswvSmallNarrow sends to the AVX2 kernel take this default
 * too. */

/* Smallest reference (l_pac, forward-strand bases) for which Intel takes the two-row sweep. */
#define KSWV_AVX2_ROWPAIR_INTEL_MIN_LPAC 100000000LL

/* The host default: nonzero for an AMD vendor, and for any other vendor when
 * l_pac >= KSWV_AVX2_ROWPAIR_INTEL_MIN_LPAC (l_pac <= 0 means unknown: off).
 * Pure, so it is unit-testable. */
int bwa3_kswv_avx2_rowpair_default(int is_amd, int64_t l_pac);

/* Record the loaded reference's l_pac for bwa3_kswv_avx2_rowpair_host_default
 * (worker_alloc_ref calls it; until then, or with l_pac <= 0, the size is unknown). */
void bwa3_kswv_set_ref_len(int64_t l_pac);

/* bwa3_kswv_avx2_rowpair_default for this host (CPU identity resolved once) and the
 * reference recorded by bwa3_kswv_set_ref_len; a set BWA3_RESCUE_ROWPAIR overrides it
 * (rescue_env_toggle, in kswv.cpp's rescue_rowpair_avx2_enabled). */
int bwa3_kswv_avx2_rowpair_host_default(void);

/* ---- AVX-512BW u8 kswv --meth additive code host default ----------------------
 *
 * The AVX-512BW u8 rescue kernel's additive-code cell for --meth matrices
 * (BWA3_RESCUE_ADDC512; kswv_freed_add_code) is a measured win on AMD Zen 4,
 * neutral-or-better on Zen 5 and a loss on Intel Sapphire Rapids (figures with
 * BWA3_RESCUE_ADDC512 in performance.md), so it defaults on for Zen 4 and Zen 5
 * only; every other model, measured or not, keeps the blend. Output is identical
 * either way; only the time differs. NEON and AVX2 use it unless
 * BWA3_RESCUE_ADDC=0. */

/* The host default: nonzero iff the identity is AMD Zen 4 (bwa3_cpu_is_amd_zen4)
 * or Zen 5 (bwa3_cpu_is_amd_zen5). Pure, so it is unit-testable on every build. */
int bwa3_kswv_avx512_addc_default(int is_amd, uint32_t family, uint32_t model);

#if defined(__x86_64__) || defined(__i386__)

/* The setting for one call: BWA3_RESCUE_ADDC512 when it is exactly "0" or "1",
 * else host_default (unset, empty, or any other value, which the caller reports:
 * bwa3_env_pin01_parse). Pure, so it is unit-testable. */
int bwa3_kswv_avx512_addc_resolve(const char *env, int host_default);

/* bwa3_kswv_avx512_addc_default for this host, resolved once. */
int bwa3_kswv_avx512_addc_host_default(void);
#endif

/* ---- AVX-512BW extension small-call routing (BswSmallNarrow) -----------------
 *
 * On a host that runs each 512-bit operation as two 256-bit halves, the AVX-512BW
 * tier sends banded-extension calls of at most kBswNarrowMax8 8-bit
 * (kBswNarrowMax16 16-bit) pairs to the AVX2 kernel (bsw_small_narrow.h).
 * Results are identical either way; only the time differs. */

/* Nonzero iff the CPU runs 512-bit vector operations as two 256-bit halves:
 * AMD family 0x19 (Zen 4; the family's Zen 3 parts have no AVX-512, so the
 * AVX-512BW tier never runs there). Zen 5 (family 0x1a) and Intel have a full
 * 512-bit datapath. Pure, so it is unit-testable. */
int bwa3_cpu_splits_512(int is_amd, uint32_t family);

/* BWA3_BSW_SMALL_NARROW: -1 for unset or empty (use the host default), 0 or 1
 * for "0" / "1", -2 for anything else (reported, then the host default). */
int bwa3_bsw_small_narrow_parse_env(const char *env);

/* Whether the AVX-512BW tier routes small extension calls to the AVX2 kernel:
 * BWA3_BSW_SMALL_NARROW when it is 0 or 1, else bwa3_cpu_splits_512 for this
 * host. Resolved once. Says nothing about the tier; only the AVX-512BW factory
 * consults it. */
int bwa3_bsw_small_narrow_enabled(void);

/* ---- AVX-512BW rescue small-call routing (KswvSmallNarrow) -------------------
 *
 * At the AVX-512BW tier make_kswv wraps the kswv kernel in KswvSmallNarrow, which
 * sends a call of at most 32 8-bit (16 16-bit) pairs to the AVX2 kernel
 * (kswv_small_narrow.h). Default on for every AVX-512BW host;
 * BWA3_RESCUE_KSWV_NARROW=0 keeps every call on the AVX-512BW kernel. Results are
 * identical either way; only the time differs. */

/* BWA3_RESCUE_KSWV_NARROW, resolved once: off if it starts with '0', else on (unset
 * or empty included; rescue_env_toggle). Only the AVX-512BW kswv factory consults it. */
int bwa3_kswv_small_narrow_enabled(void);

#ifdef __cplusplus
}
#endif

#endif /* BWAMEM3_SIMD_DISPATCH_H */
