/* src/dist_fingerprint.h -- what every process of a split run must agree on.
 *
 * When the batches of one `bwa-mem3 mem` run are aligned by several processes
 * (src/mem_dist.h), each writes what a single process would only if all of
 * them run the same program with the same settings on the same reference:
 * the batch borders come from the root's border search with the root's
 * task_size, the read numbering from the root's count, and every batch's text
 * from the aligner of the process that holds it. A process started with
 * another command line, another BWA_MEM3_CHUNK_CAP or other bwa-mem3
 * variable (which mpirun does not forward to remote nodes unless asked),
 * another version or another index would write different bytes for its
 * batches, silently.
 *
 * The index is compared by its reference: the SAM header (contig names and
 * lengths, ALT flags) and a hash of the packed sequence, loaded contig
 * metadata, ambiguous runs and effective ALT projection/exclusion mappings
 * (dist_index_hash). The seed index built from that reference (.bwt and .sa)
 * is compared by a sample: its row count, sentinel row, cumulative nucleotide
 * counts and suffix-array values at 16 fixed rows (dist_seed_index_sample).
 * This detects some stale indexes, not every mismatch: unsampled differences
 * can agree. A full comparison would read every byte of a multi-gigabyte
 * index on every rank.
 *
 * So each process describes itself as a fingerprint (a list of named fields),
 * the root sends its own to every other process, and each compares; a
 * difference stops the run and names the field. The fields are compared as
 * text, so the comparison and the encoding that carries a fingerprint between
 * processes need no MPI and are unit-tested (test/unit/test_dist_fingerprint.cpp).
 */
#ifndef BWA_DIST_FINGERPRINT_H
#define BWA_DIST_FINGERPRINT_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "bntseq.h"
#include "bwamem.h"
#include "alt_lift.h"

/* A process's fingerprint: (name, value) fields, in the order they are
 * compared. Values are arbitrary bytes. */
struct dist_fingerprint_t {
    std::vector<std::pair<std::string, std::string>> fields;
    void add(const char *name, const std::string &value) { fields.emplace_back(name, value); }
};

/* What a process of a split run is fingerprinted from. The first part is
 * known as soon as the process starts, so it is compared before the index is
 * loaded; the second only once the index is loaded and the header written. */
struct dist_fingerprint_in_t {
    /* At the start. */
    const char *version = NULL;  /* the program version (PACKAGE_VERSION) */
    int argc = 0;                /* the command line, argv[0] included */
    char *const *argv = NULL;
    std::vector<std::string> environment;   /* the bwa-mem3 variables that are set, as NAME=VALUE */
    /* Before the first batch. */
    int64_t task_size = 0;       /* bases per batch (aux->task_size) */
    int flag = 0;                /* mem_opt_t.flag */
    int n_threads = 0;           /* -t */
    std::string insert_size;     /* the fixed insert sizes (dist_insert_size_text) */
    uint64_t header_len = 0;     /* the SAM header's length and its hash */
    uint64_t header_hash = 0;
    uint64_t index_hash = 0;     /* the reference's content: dist_index_hash */
    uint64_t seed_index_sample = 0;   /* the seed index's: dist_seed_index_sample */
};

/* The fingerprint a process compares at the start, with these fields in this
 * order: version, argv (the arguments joined with NUL bytes), long_size
 * (sizeof(long)), byte_order and environment (the variables sorted and joined
 * with NUL bytes). */
dist_fingerprint_t dist_fingerprint_make_start(const dist_fingerprint_in_t &in);

/* The fingerprint a process compares before its first batch: task_size, flag,
 * threads, insert_size, header_length, header_hash, index_hash and seed_index_sample. */
dist_fingerprint_t dist_fingerprint_make_run(const dist_fingerprint_in_t &in);

/* The insert-size distribution a run was given (-I, or --insert-size-file,
 * whose file may differ from node to node behind the same name), as text:
 * "none", or each orientation's failed flag, bounds, mean and deviation. */
std::string dist_insert_size_text(const mem_pestat_t *pes0);

/* An encoding of `f` as bytes, for sending to another process. */
std::string dist_fingerprint_encode(const dist_fingerprint_t &f);

/* Decode bytes from dist_fingerprint_encode into *f: 0, or -1 (with *f
 * emptied) when they are malformed. */
int dist_fingerprint_decode(const void *data, size_t len, dist_fingerprint_t *f);

/* The longest line dist_fingerprint_diff returns, in bytes, so a caller can
 * send it in a fixed-size message. */
constexpr size_t DIST_DIFF_MAX = 400;

/* Compare this process's fingerprint with the root's: "" when they agree,
 * otherwise one line naming the first field that differs, with both values
 * ("task_size: this process has 100000, rank 0 has 20000000"); a field one
 * side lacks is reported as missing. For a field of NUL-separated items
 * (argv, environment) the first item that differs is shown, with its number
 * ("argv: item 3: this process has 16, rank 0 has 8"); a long value is shown
 * from shortly before its first difference. Bytes other than printable ASCII
 * are shown escaped, and long values cut short, so the line is shorter than
 * DIST_DIFF_MAX bytes. */
std::string dist_fingerprint_diff(const dist_fingerprint_t &mine, const dist_fingerprint_t &root);

/* A 64-bit hash of `len` bytes, continued from `h` (start from 0), that reads
 * them a word at a time: for content too large for a byte-at-a-time hash (a
 * reference's packed sequence). Not FNV-1a; equal bytes hash equal on every
 * host of the same byte order. */
uint64_t dist_content_hash(uint64_t h, const void *data, size_t len);

/* Loaded-reference identity: bntseq's scalar metadata, contig geometry,
 * names, annotations and effective is_alt, ambiguous runs, packed sequence
 * (`pac`, bns->l_pac / 4 + 1 bytes; NULL leaves it out), and the effective
 * `lift` table after exclusion: each entry's target, strand, position,
 * lengths and CIGAR, not addresses, the per-op offsets alt_lift_load derives
 * from those, or diagnostic counters. `lift` has no default: a caller passes
 * opt->alt_lift, or NULL only when it has none. Strings have explicit
 * lengths; NULL and empty agree. */
uint64_t dist_index_hash(const bntseq_t *bns, const uint8_t *pac, const alt_lift_t *lift);

/* The number of rows dist_seed_index_sample reads. */
constexpr int DIST_SEED_SAMPLE_ROWS = 16;

/* A seed index's sample: `n_rows` (the BWT's row count, reference_seq_len),
 * `sentinel` (its row of suffix 0) and sa_at(ctx, row), the suffix-array value
 * of the row, at DIST_SEED_SAMPLE_ROWS rows spread evenly over [0, n_rows),
 * the first and last included (fewer when n_rows is smaller). When supplied,
 * counts is the loaded index's five cumulative nucleotide counts: suffix
 * ordering alone cannot distinguish references with different alphabets.
 * Independent of occurrence layout (--compact-occ) and SA sampling rate: it
 * reads values, not records. The caller bounds each LF walk using
 * dist_seed_sa_resolve; a valid walk may still take up to n_rows steps. */
uint64_t dist_seed_index_sample(int64_t n_rows, int64_t sentinel, int64_t (*sa_at)(void *ctx, int64_t row), void *ctx,
                                const int64_t *counts = NULL);

/* Resolve one sampled suffix-array row through a single-step callback. 0 on
 * success, otherwise EINVAL for an invalid row/value or ELOOP for a cycle.
 * The callback reports 1 with the coordinate, or 0 with the next row, and
 * updates the accumulated LF offset. Validation only, not the hot resolver. */
int dist_seed_sa_resolve(int64_t n_rows, int64_t row,
                         int64_t (*step)(void *ctx, int64_t row, int64_t *value, int64_t *offset),
                         void *ctx, int64_t *value);

#endif
