/* Shared readers for the BWA3_RESCUE_* knobs (kswv.cpp, rescue_prune.h, rescue_band.h,
 * simd_dispatch.cpp), also used for other env knobs (the staged extension's BWA3_EXT_STAGED / BWA3_EXT_WAVES /
 * BWA3_EXT_WIDE_MINLEN / BWA3_P3_FORCE_FALLBACK, the probe rung's BWA3_PROBE_RUNG_MIN_GROUPS /
 * BWA3_PROBE_RUNG_LANE_BAND / BWA3_BSW16_PROBE_MAXLEN in bwamem.cpp; bwa3_env_pin01_parse, at
 * the end, for the 0/1 pins in lockstep_width.cpp and simd_dispatch.cpp; bwa3_env_int_strict for the
 * work-item pooling knobs, which are fatal on a bad value). Only BWA3_RESCUE_* names belong in the
 * lint-checked knob list below.
 *
 * rescue_env_int: an integer tuning knob, read once per process into a function-local static by
 * its caller. It must be a non-negative decimal integer. An unset or empty knob silently takes the
 * default; anything else (a sign, leading or trailing characters, overflow) is reported to stderr
 * and the default used, so a typo cannot silently set a knob. A caller whose default is computed
 * at run time passes a negative default as its "not set" sentinel; the report then says the
 * default is used rather than naming the sentinel.
 *
 * rescue_env_on: an on/off toggle, default on; a value starting with '0' turns it off and
 * anything else leaves it on. Not reported and not cached: kswv reads its toggles on every call so
 * a unit test can flip them in-process, and a per-call report would repeat once per batch;
 * callers that want the value once wrap it in a function-local static.
 *
 * rescue_env_opt_in: a diagnostic switch, default off; only a value starting with '1' turns it on.
 *
 * rescue_env_raw: the knob's raw value (NULL when unset), for a caller whose default is computed
 * at run time (e.g. per CPU) and that parses the value itself. Not reported and not cached.
 *
 * rescue_env_toggle: rescue_env_on's grammar for such a raw value, with the caller's default for
 * an unset or empty knob: a value starting with '0' turns it off and any other value on.
 *
 * The knobs, one per line between the markers: name, default, meaning (continuation lines are
 * indented past the name column). scripts/rescue_knobs.sh renders this list as
 * docs/_generated/rescue/knobs.md, and test/regression/rescue_docs_lint.sh checks it against the
 * knobs src/ reads, their defaults there, and the user-facing table in
 * docs/src/whats-different/performance.md. Design notes: docs/src/developer-guide/rescue.md.
 *
 * rescue-knobs:begin
 * BWA3_RESCUE_PRUNE           1     exact K-mer pruning of rescue windows (aarch64 and x86 AVX2 /
 *                                   AVX-512BW builds; scope: rescue-pruning.md); 0 also turns
 *                                   the banded passes off
 * BWA3_RESCUE_PRUNE_MAX_HITS  auto  keep the full window above this many K-mer hits; auto is 1500
 *                                   on Apple silicon and 1000 elsewhere where pruned pass-0
 *                                   parents are banded (banding on, a pass-0 cost gate above 0 and, on x86, each gap type's open plus
 *                                   extend at most 127), unless a --meth run leaves its pruned
 *                                   windows unbanded (EM-seq by default); else 400
 * BWA3_RESCUE_PRUNE_KMAX      auto  the longest K-mer the filter may use where the scoring admits
 *                                   it (5 to 8); auto is 8 on aarch64 and the x86 AVX2 /
 *                                   AVX-512BW builds, else 5; --meth included
 * BWA3_RESCUE_PRUNE_REL       1     --meth genomic / neutral scoring: 1 filter TAPS under the
 *                                   exact relation (EM-seq and collapsed scoring match converted
 *                                   copies), 0 converted copies only (TAPS not pruned), 2 or more
 *                                   the relation for every genomic / neutral run
 * BWA3_RESCUE_PRUNE_METH_X86  auto  x86 --meth pruning where the SIMD filter runs, at any -k: 0
 *                                   none (and so pass 1 banded, BWA3_RESCUE_BAND_METH); 1 runs on
 *                                   converted copies (EM-seq); 2 runs under the relation too
 *                                   (TAPS); auto is 1, except 0 on AMD Zen 5 at the AVX-512BW
 *                                   tier; values above 2 are reported, auto used; aarch64
 *                                   ignores it
 * BWA3_RESCUE_PRUNE_PROBE     auto  --meth pruning on converted copies at K = 5: keep the full
 *                                   window, unfiltered, when a sampled count of the job's 5-mer
 *                                   hits puts it above this % of the hit gate (0: filter every
 *                                   job); auto is 80 on x86, 120 on aarch64
 * BWA3_RESCUE_PRUNE_WIDE      auto  x86 filter stages run wider than 128 bits, a bit mask: 1
 *                                   hit-row scan at 512 bits, 2 first hit layer at 512 bits, 4
 *                                   later layers at 512 bits, 16 first layer without gathers, 256
 *                                   hit-row scan at 256 bits, 512 Kadane scans at 256 bits; 0 the
 *                                   128-bit filter; the 512-bit bits need AVX-512 VBMI2 at the
 *                                   avx512bw tier; auto is 768, plus 7 on Intel Sapphire
 *                                   Rapids and 19 on AMD Zen 4 (the measured models; other
 *                                   AVX-512 hosts keep 768)
 * BWA3_RESCUE_PRUNE_STATS     0     1 prints the RESCUE_PRUNE and RESCUE_BAND counters and stage
 *                                   times at exit (counted per thread: no shared-counter
 *                                   contention in an instrumented run)
 * BWA3_RESCUE_DEDUP_SKIP      1     skip a post-rescue dedup proven to be a no-op, and append a
 *                                   new region without one where that is provably exact
 * BWA3_RESCUE_SKIP_REUSE      1     reuse a rescue skip set instead of scanning the mate list: the
 *                                   set the pre step recorded, after the kernels while the list is
 *                                   unchanged, and binary searches of a sorted list many anchors
 *                                   rescue into
 * BWA3_RESCUE_POST_RB_INDEX   1     once a rescue has changed the mate list, answer the later
 *                                   anchors' skip sets from a sorted copy of its rb values kept
 *                                   up to date across the calls (16 or more anchors left, 64 or
 *                                   more mate regions) instead of scanning the list; needs
 *                                   BWA3_RESCUE_SKIP_REUSE=1
 * BWA3_RESCUE_REG_INDEX       1     mem_rescue_list_insert's settled-list overlap check: from the
 *                                   second check on a list of 32 or more regions, answer it from
 *                                   an index of the list sorted by re instead of scanning the list
 *                                   (0: always scan)
 * BWA3_RESCUE_REPEAT          1     a rescue job repeating one of the last eight filtered jobs byte
 *                                   for byte reads that job's result instead of being enqueued again
 * BWA3_RESCUE_FSCAN           1     the 11-op kswv rescue cell in every SIMD body; 0 also selects
 *                                   the banded DP's original cell
 * BWA3_RESCUE_USQADD          1     u8 kswv: one saturating add per cell instead of the biased
 *                                   add / subtract pair (NEON; the AVX2 and AVX-512BW FScan bodies
 *                                   do it in the signed H - 128 domain, at open-plus-extend sums
 *                                   up to 127)
 * BWA3_RESCUE_ROWPAIR         1     NEON kswv (8- and 16-bit) and the AVX2 and AVX-512BW u8 kswv
 *                                   FScan bodies: sweep two target rows per pass (0: one). In the
 *                                   AVX2 body (also the AVX-512BW tier's small calls,
 *                                   BWA3_RESCUE_KSWV_NARROW) unset is a per-CPU default instead: on
 *                                   for AMD, and on Intel only for a reference of at least 100 Mbp;
 *                                   a set value forces it there too (0: one row)
 * BWA3_RESCUE_ADDC            1     NEON and AVX2 u8 kswv (also the AVX-512BW tier's small calls,
 *                                   BWA3_RESCUE_KSWV_NARROW): score a --meth matrix with the
 *                                   additive code (0: the xor lookup plus the freed-cell compare and
 *                                   blend)
 * BWA3_RESCUE_ADDC512         auto  AVX-512BW u8 kswv: score a --meth matrix with the additive
 *                                   code (one add and one lookup per cell) instead of the xor
 *                                   lookup plus the freed-cell compare and blend; auto is on for
 *                                   AMD Zen 4 and Zen 5 only, off elsewhere (0 forces the blend,
 *                                   1 the additive code; NEON and AVX2: BWA3_RESCUE_ADDC)
 * BWA3_RESCUE_LAZYQE          1     NEON kswv two-row sweep: recover the query end after the row
 *                                   instead of inline
 * BWA3_RESCUE_SCORE2_BITS     1     u8 kswv score2/te2 scan: visit only each lane's rows at or above
 *                                   minsc (0: walk every row)
 * BWA3_RESCUE_PADCOLS         1     u8 kswv (the NEON body and the AVX2 and AVX-512BW signed-domain
 *                                   FScan bodies): take the diagonal as is in a lane group's all-pad
 *                                   query columns, where the score is provably 0 (0: gather it)
 * BWA3_RESCUE_QE_REVSCAN      1     kswv lazy query-end rescan (NEON 8- and 16-bit, AVX-512BW u8,
 *                                   AVX2 8- and 16-bit): rescan a query-end block last to first
 *                                   (0: first to last with a found mask)
 * BWA3_RESCUE_KSWV_NARROW     1     at the AVX-512BW tier, run a kswv call of at most 32 8-bit (16
 *                                   16-bit) pairs on the AVX2 kernel (KswvSmallNarrow; 0: every
 *                                   call on the AVX-512BW kernel; 16-bit calls mixing stop targets,
 *                                   or past the int16 gap bound, always run on the AVX-512BW one)
 * BWA3_RESCUE_BAND            1     run rescue jobs as diagonal bands (NEON, AVX2 or 64-lane
 *                                   AVX-512BW kernel)
 * BWA3_RESCUE_BAND_COST       auto  band a pass-0 parent iff its band cells cost less than this %
 *                                   of the hull's; auto is 100 on aarch64 (NEON), else 60
 * BWA3_RESCUE_BAND_R2         1     run round 2 banded (0: kswv on the hull)
 * BWA3_RESCUE_BAND_TIGHT      8     threshold offset of the tight top band (0: off)
 * BWA3_RESCUE_BAND_SINGLE     1     aarch64: run a declined hull or an N-free FULL window as one band
 *                                   on the band kernel (0: kswv)
 * BWA3_RESCUE_LAZY            1     lazy score2: band at the ungapped floor (no DP where one diagonal
 *                                   reaches it), score2 where emit reads it; aarch64: one-band
 *                                   parents too, with overlapping windows sharing rows (0: all off)
 * BWA3_RESCUE_LAZY_INLINE     1     lazy score2: compute a pending score2 where emit first reads it (0:
 *                                   snapshot the pair and redo it at the end of the chunk)
 * BWA3_RESCUE_LAZY_SCALAR     8     lazy score2, redo path: a flush of fewer pending jobs than this
 *                                   scores each on its own instead of as one kswv lane group
 *                                   (0: always kswv)
 * BWA3_RESCUE_BAND_P1         2     pass-1 banding: 0 none, 1 banded parents only, 2 every
 *                                   eligible 8-bit job
 * BWA3_RESCUE_BAND_P1_COST    130   band a pass-1 job iff its per-row cells cost less than this %
 *                                   of kswv's
 * BWA3_RESCUE_BAND_KERNEL     2     banded-DP kernel while BWA3_RESCUE_FSCAN is on: 0 original
 *                                   cell, 1 fused cell, 2 fused cell on two rows per step
 * BWA3_RESCUE_BAND_SHIFT      1     shift each lane's band so a lane group's query offsets align
 * BWA3_RESCUE_BAND_512        auto  at the AVX-512BW tier, run a band group of 64 lanes iff 100 x its
 *                                   cells <= this x the two 32-lane groups' (0: always 32); auto 82,
 *                                   or 0 on Zen 4 (AMD family 0x19)
 * BWA3_RESCUE_BAND_P1_EXACT   1     group pass-1 band lanes by exact band width (0: by width class,
 *                                   as pass 0)
 * BWA3_RESCUE_BAND_METH       auto  --meth banding (the group's matrix): 0 never; 1 both passes
 *                                   except on top of converted-copy pruning (EM-seq); 3 as 1, and
 *                                   pass 1 on top of converted-copy pruning too; 2, or 4 and up,
 *                                   always; auto is 1 on aarch64 and 3 on x86
 * BWA3_RESCUE_METH_SORT_SKIP  1     x86 --meth: score an OT / OB rescue group with no narrowed
 *                                   window in enqueue order (0: length-sort every group, as
 *                                   aarch64 does, in a run that sorts at all: pruning or
 *                                   --rescue-kmer); aarch64 ignores it
 * BWA3_RESCUE_ROUND_JOBS     256   a paired-end SAM item's mate rescue runs in rounds of whole
 *                                   blocks; a round closes once it holds this many jobs (0: one
 *                                   round per item)
 * BWA3_RESCUE_ROUND_STATS     0     1 prints the rescue-round counters at exit
 * BWA3_RESCUE_LONG_STAGE_MB   1023  MiB of rescue windows the current rescue round may have staged
 *                                   (each thread stages its own), counting a window of 32768 to
 *                                   65535 rows that arrives: within it the window runs on the batched
 *                                   kernels, else on scalar ksw_align2, with the same result (at
 *                                   most 1023; 0: always scalar)
 * rescue-knobs:end */
#ifndef BWA_MEM3_RESCUE_ENV_H
#define BWA_MEM3_RESCUE_ENV_H

#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static inline int rescue_env_int(const char *name, int dflt)
{
    const char *e = getenv(name);
    if (!e || !*e) return dflt;
    char *end = NULL;
    errno = 0;
    /* strtol skips leading whitespace and takes a sign, so require a digit first. */
    const long x = (e[0] >= '0' && e[0] <= '9') ? strtol(e, &end, 10) : -1;
    if (x < 0 || errno || *end || x > INT_MAX) {
        /* A negative dflt is the caller's "not set" sentinel for a default it computes at run time
         * (per tier or CPU), so name that instead of the sentinel. */
        if (dflt < 0) fprintf(stderr, "ERROR: %s=\"%s\" is not a non-negative integer; using the default.\n", name, e);
        else fprintf(stderr, "ERROR: %s=\"%s\" is not a non-negative integer; using %d.\n", name, e, dflt);
        return dflt;
    }
    return (int)x;
}

static inline bool rescue_env_on(const char *name)
{
    const char *e = getenv(name);
    return !e || e[0] != '0';
}

static inline bool rescue_env_opt_in(const char *name)
{
    const char *e = getenv(name);
    return e && e[0] == '1';
}

/* A work-item pooling knob (BWA3_XBATCH_SAM / BWA3_XBATCH_EXT and BWA3_EXT_ROUND_SEEDS in bwamem.cpp,
 * BWA3_BATCH_PURGE in fastmap.cpp), where a bad value is an error rather than a fallback: `e` is the
 * knob's value (getenv). Unset or empty gives `dflt`; otherwise the whole value must be a decimal
 * integer in [lo, hi] with a digit first (no sign or whitespace) and no overflow, else *bad is set
 * and `dflt` returned (the caller reports the value and exits). Callers decide whether a knob
 * applies: BWA3_XBATCH_SAM is not parsed for reads without a separate paired-end SAM pass. */
static inline long long bwa3_env_int_strict(const char *e, long long lo, long long hi, long long dflt,
                                            bool *bad)
{
    *bad = false;
    if (e == NULL || *e == '\0') return dflt;
    char *end = NULL;
    errno = 0;
    const long long x = (e[0] >= '0' && e[0] <= '9') ? strtoll(e, &end, 10) : -1;
    if (end == NULL || *end != '\0' || errno == ERANGE || x < lo || x > hi) {
        *bad = true;
        return dflt;
    }
    return x;
}

/* A 0/1 pin of a per-host default: -1 for unset or empty (take the default), 0 or 1 for exactly
 * "0" / "1", -2 for anything else (the caller reports it, then takes the default). Shared by the
 * named *_parse_env functions of such knobs (lockstep_width.cpp, simd_dispatch.cpp). */
static inline int bwa3_env_pin01_parse(const char *env)
{
    if (env == NULL || env[0] == '\0') return -1;
    if (strcmp(env, "0") == 0) return 0;
    if (strcmp(env, "1") == 0) return 1;
    return -2;
}

static inline const char *rescue_env_raw(const char *name) { return getenv(name); }

static inline int rescue_env_toggle(const char *raw, int dflt)
{
    if (raw == NULL || raw[0] == '\0') return dflt != 0;
    return raw[0] != '0';
}

#endif
