#ifndef BWA_LIBSAIS_BUILD_H
#define BWA_LIBSAIS_BUILD_H

#include <cstdint>
#include <string>

struct LibsaisBuildOpts {
    int64_t     max_memory_bytes = 0;
    int         num_threads      = 0;
    std::string tmpdir;
    /* Emit the unpacked `<prefix>.0123` reference. Defaults false: `mem`
     * pac-fetches the original reference from `<prefix>.pac` on demand and
     * never reads `.0123` (~8x the `.pac`; ~6.4 GB on hg38, ~13 GB for a
     * doubled --meth seed). The FM build itself never consumes the `.0123`.
     * Set true only to emit it for an external consumer (e.g. bwa-mem2). */
    bool        emit_unpacked_ref = false;
    /* True when --max-memory came from the command line rather than from
     * host detection. Only affects diagnostics: a "retry on a bigger host"
     * hint is noise when the binding constraint is the user's own flag. */
    bool        max_memory_user_specified = false;
    /* SA sample-rate shift passed to the streaming FM-index writer: one SA
     * row in (1<<sa_compx) is stored. Defaults to the historical rate (3,
     * i.e. 1/8) so a caller that doesn't set it builds byte-identical
     * indexes to before this field existed; a CLI flag to override it is
     * wired up by the caller in bwtindex.cpp, not here. */
    int         sa_compx           = 3;
    /* How many suffixes to sort at once (src/blockbwt.c); 0 builds a full suffix
     * array. -1, unset, decides by the length of the text: eight batches once its
     * suffix array would need 64-bit entries, a suffix array below that. For
     * tests, which set it through BWA_INDEX_SA_BLOCK. */
    int64_t     sa_block           = -1;
};

// True when the suffix array of a doubled text of length `N` needs 64-bit
// entries, which double its cost per suffix.
bool libsais_sa_is_64bit(int64_t N);

// Estimated peak bytes for a build over a doubled text of length `N`
// (= 2 * l_pac) with these options, of which only sa_compx and sa_block matter.
// 8 B/base on the int32 SA path. Once `N` would force the int64 SA, the build sorts
// suffixes in batches instead: 3 B/base plus the sampled SA, 8 B per (1<<sa_compx)
// bases. (With sa_block = 0 it uses the int64 SA, at 12 B/base.) All cover measured
// peaks with margin, except that macOS, which also counts pages freed since in a
// process's maximum RSS, reports 4.5 B/base for a text of one base. Exposed so
// callers can preflight a build they have not started yet.
int64_t libsais_estimate_peak_bytes(int64_t N, const LibsaisBuildOpts& opts);

// What `index --meth` needs for a reference of `l_pac` bases. It builds the original
// index and then a seed index, whose text is twice as long, in one process.
struct MethBudget {
    int64_t orig_bytes;     // estimate for each of the two builds
    int64_t seed_bytes;
    int64_t need_bytes;     // the larger one
    bool    seed_dominates; // the seed needs clearly more than the original
    int64_t ref_bases;      // length of the reference that decides need_bytes
};
MethBudget libsais_meth_budget(int64_t l_pac, const LibsaisBuildOpts& opts);

// Report a memory-budget shortfall on stderr in one standard form, naming what
// is needed, the budget, and the remedies. `what` labels the build being
// refused (e.g. "index"); `ref_bases` is the reference length in bp.
void libsais_report_budget_shortfall(const char* what, int64_t need_bytes,
                                     int64_t budget_bytes, bool budget_user_specified,
                                     int64_t ref_bases);

// The build options `bwa-mem3 index` hands the FM-index build through the
// environment (BWA_INDEX_THREADS, BWA_INDEX_MAX_MEMORY, BWA_INDEX_TMPDIR,
// BWA_INDEX_MAX_MEMORY_USER), and BWA_INDEX_SA_BLOCK, which only tests set.
// Unset variables keep the defaults above; a malformed value is fatal (exit 1).
// emit_unpacked_ref and sa_compx are not read from the environment.
LibsaisBuildOpts libsais_build_opts_from_env();

// The memory-budget check for a build over a doubled text of length
// `N`. Returns 0 when the estimate fits opts.max_memory_bytes (or no budget is
// set); otherwise reports the shortfall on stderr and returns 3, the exit code
// `index` uses for a rejected budget. libsais_build_fm_index runs it before it
// writes anything, and `index` relies on that: its FM build writes into a
// staging directory, so a refused build leaves the files at the prefix alone.
int libsais_check_budget(int64_t N, const LibsaisBuildOpts& opts);

// Build the bwa-mem3 FM index, from libsais's generalized suffix array or, for
// a large reference, by sorting the suffixes in batches. Precondition:
// `<prefix>.pac` and `<prefix>.ann` already exist, with the .pac encoding the
// forward-only bases emitted by bns_fasta2bntseq (l_pac bases, 2-bit, alphabet
// A=0 C=1 G=2 T=3; N was replaced by a pseudo-random base).
//
// Emits `<prefix>.bwt.2bit.64` (and, only when opts.emit_unpacked_ref is set,
// `<prefix>.0123`), byte-identical to the historical sais-lite-based build.
int libsais_build_fm_index(const char* prefix, int64_t pac_len,
                           const LibsaisBuildOpts& opts);

#endif
