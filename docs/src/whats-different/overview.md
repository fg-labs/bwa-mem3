# What's Different from bwa-mem2

This section explains why bwa-mem3 diverges from upstream
[bwa-mem2/bwa-mem2](https://github.com/bwa-mem2/bwa-mem2)'s `master` branch:
curated pages that group the changes by category and give the rationale for each
class. Exhaustive per-change tracking lives in git history and the GitHub PR
list; a separate catalog records which fork changes were proposed upstream and
how each was received.

bwa-mem3 is **not byte-identical** to bwa-mem2. Upstream reproduces the original `bwa` exactly; bwa-mem3 does not — it emits extra SAM tags, fixes crashes and SIMD scoring bugs, and changes tie resolution. On the data tested, the core alignment (position, CIGAR, MAPQ, FLAG) is preserved, but the SAM byte stream is not. See [Equivalence with bwa-mem2](equivalence.md) for the field-by-field comparison.

## How this section is organized

Each page covers one category of change:

- [Alignment modes: plain, `--compat`, `--fast`](modes.md) — the three ways to run bwa-mem3 and how each one changes the output, side by side. Start here if you just want to know which mode to use.
- [Equivalence with bwa-mem2](equivalence.md) — what is and isn't preserved, with the verified concordance check and the declared-divergence catalog.
- [Correctness fixes](correctness.md) — upstream bugs fixed in bwa-mem3 (the kswv `score2` series, the proper-pair regression, the zero-init crash, the SMEM overflow, `@PG` tab-escaping).
- [Performance improvements](performance.md) — lockstep SMEM batching, batched `-H` ingestion, libsais FM-index construction, and the consolidated mapping speedups.
- [Features](features.md) — `--meth`, mimalloc, `--supp-rep-hard-cap`, `bwa-mem3 shm`, the `HN:i` tag, and `--bam=LEVEL`.
- [Architecture support](arch-support.md) — Linux ARM64/aarch64, `arch=avx512bw`, and the NEON / AVX2 kswv mate-rescue kernels.
- [Build & infrastructure](build-infra.md) — the doctest framework, version stamping, PGO targets, flag forwarding, and the CI matrix.

The exhaustive per-PR record is git history and the [GitHub PR list](https://github.com/fg-labs/bwa-mem3/pulls?q=is%3Apr+is%3Amerged+base%3Amain); the pages here explain the *why* behind each class. For the fork changes that were proposed back upstream — and where each stands — see [**Fork changes vs. upstream**](../reference/pr-catalog.md).

## Notable fork-level changes

- **Vendored mimalloc allocator**: `ext/mimalloc` is pinned at `v3.4.5` and
  linked into every binary by default (`USE_MIMALLOC=1`). Linux uses
  `--whole-archive` static linkage; macOS uses dyld-interposed shared linkage.
  `USE_MIMALLOC=1` is the supported and recommended default on all
  platforms; `USE_MIMALLOC=0` is provided as a best-effort opt-out and is
  CI-gated on Linux x86 only. See [Features](features.md) for details.

- **`--supp-rep-hard-cap INT`** (opt-in, default disabled): forces MAPQ=0 on
  supplementary alignments whose chain contains a seed with `>=INT` genome
  occurrences. Addresses the long-standing bwa/bwa-mem2 issue where a supp
  fragment that maps to many places standalone (e.g. a short read in a CCATCC
  repeat) inherits a high MAPQ from its primary because the supp's competing
  repetitive chains get filtered out during the full-read pipeline and
  therefore never contribute to its `sub`/`sub_n`. See
  [upstream #260](https://github.com/bwa-mem2/bwa-mem2/issues/260) for the
  reporter case. Primary MAPQ is unaffected; default output is byte-identical
  to stock bwa-mem2. Typical values are 5–20 (lower = more aggressive); the
  upstream #260 repro drops from MAPQ=60 to MAPQ=0 at `--supp-rep-hard-cap 18`.

- **`--md {full|short|none}`** (default `full`, unchanged output): `short`
  lists only the mismatches `NM` counts, so under `--meth` it drops the
  conversions the scoring frees; `none` writes no `MD` and is refused by
  `--compat` unless `--compat-allow-divergent` is given (then it warns). Added in
  [#754](https://github.com/fg-labs/bwa-mem3/pull/754). See [Features](features.md#--md-fullshortnone-md-tag-form-pr-754).

- **`--seed-order STR`** (opt-in, default `off`): `local-longest` orders each
  read's seeds by read position and, at the same position, longest first, so a
  contained shorter seed can be absorbed into the longer seed's chain instead of
  being extended (`global-longest` sorts
  all of a read's seeds longest-first). Not byte-identical; any value other than
  `off` is a hard error with `--compat` unless `--compat-allow-divergent` is
  given (then it warns). Added in [#186](https://github.com/fg-labs/bwa-mem3/pull/186). See
  [Features](features.md#--seed-order-seed-reordering-before-chaining).

- **`--chunk-cap INT`** (opt-in, default `0` = off): bounds the auto-scaled
  `chunk_size × -t` batch target so very high `-t` keeps the read/compute/write
  pipeline overlapped. When the cap engages (it is below the auto-scaled target)
  it can re-partition the input, so alignment records can differ from bwa/bwa-mem2;
  a cap at or above the target changes nothing, and `-K` bypasses it. An
  explicit nonzero cap is a hard error with `--compat` unless
  `--compat-allow-divergent` is given (then it warns). `--fast` implies a
  256,000,000-base cap; `--fast --chunk-cap 0` turns it off. The
  `BWA_MEM3_CHUNK_CAP` environment variable, meant for cap sweeps, overrides
  both, and `--compat` does not check it, so setting it under `--compat` can
  engage the cap, and change paired-end records, with no error (only the
  `chunk cap engaged` notice on stderr). Opt-in since
  [#298](https://github.com/fg-labs/bwa-mem3/pull/298). See
  [CLI → mem `--chunk-cap`](../cli/mem.md#--chunk-cap-int--upper-bound-on-the-auto-scaled-batch-size).

- **`--legacy-reader`** (opt-in): reads input with the previous
  `gzFile`/`kseq` reader instead of the default content-detecting fast reader.
  For inputs both readers parse identically and partition into equivalent
  batches, alignment records are expected to be unchanged; this is not a
  verified cross-host or cross-SIMD-tier guarantee. The `@PG` `CL:` field differs,
  since it records the flag. Unusual inputs, such as a CRLF-only blank line
  inside a multiline FASTA sequence, can be parsed differently even within one
  batch and are outside this expectation. This parsing difference dates to
  [#153](https://github.com/fg-labs/bwa-mem3/pull/153).
  It exists for A/B baselining and as an escape hatch. See
  [CLI → mem `--legacy-reader`](../cli/mem.md#--legacy-reader--use-the-legacy-input-reader).

- **`--proper-pair-from-emitted`** (opt-in, default disabled): derives the
  proper-pair `FLAG` bit (`0x2`) from the alignment bwa-mem3 actually emits
  rather than the top-scoring region. bwa and bwa-mem2 both use the top-scoring
  region, so this deviates from both and is a hard error with `--compat`
  (overridable via `--compat-allow-divergent`). It has
  no effect without a `.alt` sidecar — the two derivations differ only for reads
  with ALT hits. This was the default until
  [#362](https://github.com/fg-labs/bwa-mem3/issues/362); see
  [Correctness fixes](correctness.md).

- **`--fastq-list FILE`** (opt-in): aligns every FASTQ or pair that a CSV file
  lists into one output, each row with its own read group and with the records of
  a run on it alone ([#1048](https://github.com/fg-labs/bwa-mem3/pull/1048)).
  See [CLI → mem `--fastq-list`](../cli/mem.md#--fastq-list-file--many-fastqs-each-with-its-own-read-group).

- **`--tie-break name`** (opt-in, default `index`): seeds the equal-score
  tie-breaks (which equal-score alignment is primary, which equally good pairing
  is emitted) from a hash of the read name instead of the read's position in the
  input, so reordered, subset or sharded input places each read the same way.
  The default matches bwa and bwa-mem2, except on `-p` input that mixes pairs and
  single reads ([#1058](correctness.md#smartpe-template-ids)); `name` is a hard error with `--compat`
  (overridable via `--compat-allow-divergent`). See
  [CLI → mem `--tie-break`](../cli/mem.md#--tie-break-str--what-seeds-equal-score-tie-breaks).

- **`--alt-project MODE`** (opt-in, default off): with an ALT-aware index, lifts
  alignments to ALT contigs onto the primary assembly before pairing and MAPQ,
  where the `.alt` CIGAR describes them, so ALT haplotypes can decide where a read
  is placed; lifted reads are written on the primary assembly, and other ALT hits
  stay on the ALT (`--alt-project keep-alt`) or are dropped so no header line or
  alignment field names an ALT contig, only the provenance tags `XL:Z` and `OA:Z`
  (`--alt-project primary`). Neither upstream can do this
  ([#775](https://github.com/fg-labs/bwa-mem3/pull/775)); it is a hard error with
  `--compat` (overridable via `--compat-allow-divergent`). See
  [CLI → mem `--alt-project`](../cli/mem.md#--alt-project-mode--let-alt-haplotypes-decide-placement).

- **`bwa-mem3 pestat` and `mem --insert-size-file FILE`** ([#970](https://github.com/fg-labs/bwa-mem3/pull/970); opt-in, default off):
  `pestat` estimates the paired-end insert-size distribution once, from a
  read-name-hash sample of the whole input, and `--insert-size-file` makes every
  batch use it instead of its own per-batch estimate, so the distribution, and the
  proper-pair bounds and mate-rescue windows it sets, do not depend on `-K`, `-t`
  or input order. Equal-score pairings still follow input position unless
  `--tie-break name` is also given. `--compat` takes a file only when only FR is
  estimated, its std is above 0 and `-I` accepts its mean and std (it is then
  that `-I`); any other file is a hard error there (overridable via
  `--compat-allow-divergent`). See [CLI → pestat](../cli/pestat.md) and
  [CLI → mem `--insert-size-file`](../cli/mem.md#--insert-size-file-file--insert-size-distribution-from-pestat).

## Version stamping

`PACKAGE_VERSION` (the value reported by `bwa-mem3 version` and written to
the `@PG VN:` SAM header field) is generated at build time by the Makefile
from `scripts/version.sh`, which reads the base version from `version.txt`.

- No manual bumping required: release-please rewrites `version.txt` in the
  release PR.
- A git checkout that is not cleanly at the release tag gets an
  informational `-<sha>` and/or `-dirty` suffix; a source tarball, even one
  unpacked inside another work tree, prints the bare version. The full table
  is in [Version stamping](../developer-guide/release.md#version-stamping).
- `src/version.h` is generated and `.gitignore`d; `make clean` removes it.

## Branching and update policy

- `master` tracks upstream unchanged.
- `main` is `upstream/master` plus the commits above. Rebased onto upstream roughly quarterly, or sooner when an upstream release we care about lands.
- Contributions go via PR targeting `main`. CI and CodeRabbit gate merges.
- A PR that proposes one of its changes back to an upstream project (bwa-mem2 or Heng Li's `lh3/bwa`), or learns the upstream disposition of one, should record it on the [Fork changes vs. upstream](../reference/pr-catalog.md) page. There is no longer a mandatory per-PR table row — git history and the GitHub PR list are the source of truth for the change list itself.

## Consuming

Clone this repo and check out `main`:

```bash
git clone https://github.com/fg-labs/bwa-mem3.git
cd bwa-mem3
git checkout main
```

Or vendor the branch into a downstream repo by pinning to a specific
commit (not the branch tip) so your build is reproducible.

## Relationship to upstream

We submit the generally-useful fixes and features carried here as PRs against
[bwa-mem2/bwa-mem2](https://github.com/bwa-mem2/bwa-mem2) when the upstream
maintainers are actively merging; while they are not, fixes land here first
and we drop them from `main` once they appear upstream.

---

**See also:**
[Equivalence with bwa-mem2](equivalence.md) ·
[Correctness fixes](correctness.md) ·
[Performance improvements](performance.md) ·
[Features](features.md) ·
[Fork changes vs. upstream](../reference/pr-catalog.md) ·
[Developer Guide → Contributing](../developer-guide/contributing.md)
