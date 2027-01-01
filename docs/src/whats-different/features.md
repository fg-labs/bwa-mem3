# Features

This page covers user-facing features added to bwa-mem3 on top of upstream
bwa-mem2. None of these features change default behavior: output produced by
`bwa-mem3 mem` without any of these flags is byte-identical to the
corresponding bwa-mem2 output (except for the `@PG` `ID:` and `PN:` fields
which now read `bwa-mem3`).

## `--meth` bisulfite alignment mode (PR #13)

`--meth` adds native bisulfite/EM-seq alignment to `bwa-mem3 index` and
`bwa-mem3 mem` in a single binary — no Python, no separate post-processing step,
no [bwameth.py](https://github.com/brentp/bwa-meth) dependency. The default
`--meth-scoring genomic` (and `--meth-scoring neutral`, the `--meth=taps` /
`--meth=5base` default) is variant-aware scoring bwameth cannot produce;
`--meth-scoring collapsed` reproduces bwameth.py's read *placement* (a placement
drop-in, not a byte-for-byte clone). `--meth=5base` (Illumina 5-base)
selects the TAPS chemistry and is record-for-record identical to `--meth=taps`
([5-base libraries](../methylation/5base.md),
[#650](https://github.com/fg-labs/bwa-mem3/pull/650)). For EM-seq with `genomic` scoring (the
defaults), `--meth-mapq conversion-blind` (the default there) caps the MAPQ of each read (at
every length unless `--meth-mapq-max-len` limits it) at an estimate of the MAPQ it gets with
the mirror cell free (its alignments repriced on their genomic gap placement), so a retained
methylated `C` does not make a read look unique; a lowered record keeps its uncapped MAPQ in
`YQ:i`, and `--meth-mapq scoring` gives the previous output ([#817](https://github.com/fg-labs/bwa-mem3/pull/817)).

```bash
bwa-mem3 index --meth ref.fa          # once per reference
bwa-mem3 mem --meth ref.fa R1.fq R2.fq | samtools sort -o out.bam
```

`index --meth -p PREFIX` selects the output location. `--meth-only` skips the ordinary FM-index for a seven-file methylation-only layout, and `--keep-meth-fasta` retains the otherwise temporary conversion. Replacing existing outputs requires `--force`. See [index output and lifecycle options](../cli/index-cmd.md#--meth-only--omit-the-ordinary-fm-index).

`index --meth` builds a dual index: the normal index over the original reference
plus a converted **seed** index `<ref>.meth.*` (over a temporary FASTA, a doubled
reference with `f`-prefixed C→T and `r`-prefixed G→A contigs). Reads seed in that
3-letter space but are scored against the original 4-letter reference, so the
index layout is **not** the same as bwameth.py's single `.bwameth.c2t` reference.

`mem --meth` projects each read (R1 C→T, R2 G→A) to find seeds in the `.meth`
index, preserving the original bases on the first-class `bseq1_t.meth_orig_seq`
field (the `YS:Z`/`YC:Z` comment carriers it replaced are no longer written, and
a FASTQ comment carrying either is filtered from the BAM). It then extends and **scores against the original 4-letter reference** with
a per-strand asymmetric matrix, writes one `@SQ` per original reference
sequence straight from the original reference
([#174](https://github.com/fg-labs/bwa-mem3/pull/174), which moved seeds onto
original coordinates and removed the `f`/`r` header-rewrite step), emits
Bismark-compatible `XR:Z` (read conversion
direction), `XG:Z` (genome strand), and `XM:Z` (per-base methylation call string)
auxiliary tags, restores the original bases into the BAM SEQ field for CpG-calling
tools, optionally applies a chimera QC heuristic (longest M/=/X run < 44% of read
length → set `0x200`, clear proper-pair `0x2`, cap MAPQ at 1) when `--chimera-qc`
is passed (off by default), and writes a `@PG ID:bwa-mem3-meth` entry.

In `--meth-scoring collapsed` mode this approximates bwameth.py's read *placement*
(chrom, pos) for the standard case (some `POS` values still differ, so re-validate
if you depend on bwameth's exact placement; see
[bwameth.py drop-in mapping](../methylation/bwameth-mapping.md)), while scoring against the original reference
rather than in collapsed space — so it is not byte-for-byte identical to bwameth
output. Stacks on PR #12 (`--bam`). See the
[Methylation Reference](../methylation/overview.md) for full details.

## `--meth-context {all|cpg}` CpG-only conversion scoring

*Introduced in [PR #663](https://github.com/fg-labs/bwa-mem3/pull/663).*

**Default: `all`**, for every chemistry: a conversion is free at every
reference `C`, and alignment records are byte-identical to a run without the
option (only the `@PG` `CL:` record differs). The opt-in `cpg` frees a
conversion only at a CpG, so a C→T at a non-CpG `C` scores as a mismatch and
counts toward `NM`; `XM:Z` is unchanged. `cpg` requires `--meth=taps` or
`--meth=5base` and a `--meth-scoring` other than `collapsed`. See
[Flags → --meth-context](../methylation/flags.md#--meth-context-allcpg) and
[Illumina 5-base → Choosing --meth-context cpg](../methylation/5base.md#choosing---meth-context-cpg)
for the accuracy and run-time measurements.

## `--meth-seed-prune` bisulfite seed prune

*Introduced in [PR #441](https://github.com/fg-labs/bwa-mem3/pull/441).*

Under `--meth`, seeds are found in collapsed 3-letter (C→T / G→A) space, which is
intrinsically less specific: a short *k*-mer has ~2 orders of magnitude more
genome-wide hits than in 4-letter space, so seeding over-produces short,
high-multiplicity **spurious** SMEMs (measured 3–7× the DNA seed volume, ~95%
spurious on WGS/WES/em-seq) while the read's true placement still keeps a long,
near-unique SMEM. That spurious volume drives the FM-index SA-lookup and
mate-rescue work that dominate the `--meth` wall. `spec30` is deliberately
conservative and removes ~⅔ of total seed volume — not the full ~95% spurious
fraction — so that genuinely informative short seeds in ambiguous reads are
retained rather than chasing the last of the spurious tail.

`--meth-seed-prune` drops those short, repetitive SMEMs **before** SA resolution
(an in-place compaction of the SMEM array in `mem_chain_seeds`, so the SA
prefetch, resolve loop and chaining all see the pruned set), always keeping each
read's longest SMEM so a read is never left seedless. Modes:

- `spec30` (**default under `--meth`**, recommended; with a `.alt`, see
  [below](#with-alt-contigs-the-prunes-alt-realign)): a per-read two-regime rule.
  Let `M` be the read's longest SMEM length. If `M < 30` the read is in the
  3-letter random-match regime (nothing trustworthy) → keep all seeds; otherwise
  keep seeds with `len ≥ 25`, or unique (`SA-count == 1`) and `len ≥ 22`.
- `baseline`: drop `len < 25 AND SA-count > 1`.
- `off`: no prune — byte-identical to the pre-prune seeding.

```
bwa-mem3 mem --meth ref.fa R1.fq R2.fq              # spec30 on by default
bwa-mem3 mem --meth --meth-seed-prune=off ref.fa …  # exact pre-prune seeding
```

Measured (em-seq 5M reads, hg38, 16-vCPU arm64 host, NEON tier, clang-19, `-t 16`
at the default `-K` batch of chunk_size × `-t`): **~30% whole-aligner wall
reduction**, truth-based accuracy identical at `mapq ≥ 20`,
whole-aligner concordance 99.05% identical placement (the residual changes are
low-MAPQ multimapper reshuffling). Unlike the non-`--meth` speed levers this is **on by
default**: `--meth` is bwa-mem3-native (bwa/bwa-mem2 never had a bisulfite mode),
so there is no upstream reference output to stay byte-identical to;
`--meth-seed-prune=off` is the escape hatch for exact reproducibility. It is
**not byte-identical vs `off`** (a reviewed seeding semantics change; see
[equivalence](equivalence.md)). The prune itself is gated on `--meth`, so it has
no effect on the non-`--meth` path; that path stays byte-identical (the shared
resolve loop was hardened for the single-SMEM-batch case the prune makes routine,
a change that is byte-identical for every batch with ≥ 2 SMEMs — i.e. all
realistic non-`--meth` input; see [equivalence](equivalence.md)). Env
`BWAMEM3_METH_SEED_PRUNE` / `BWAMEM3_METH_PRUNE_{T,L,U,KB}` override the flag and
thresholds for A/B testing.

### With ALT contigs: the prune's ALT realign

*Introduced in [#1023](https://github.com/fg-labs/bwa-mem3/pull/1023). Reported in
[#908](https://github.com/fg-labs/bwa-mem3/issues/908) (item 31) and first addressed in
[#962](https://github.com/fg-labs/bwa-mem3/pull/962) by @BenjaminDEMAILLE.*

The figures above were measured on an index without a `.alt`. The prune keeps a read's longest
seed, and for a read from an ALT copy that is its exact match there, while the seeds it shares
with the primary assembly can all be short and repetitive: `spec30` and `baseline` drop them, and
the primary-assembly hit is never found. With an ALT copy at about 2% divergence that `.alt` lists
without a lift, both ends of such a pair landed on the ALT at MAPQ 60 with `XS:i:0`, and
`--alt-project primary` wrote them unmapped.

On an index with a `.alt` the prune therefore stays on, and a read whose pruned alignment is left
with a **live ALT hit** is aligned again without the prune, together with its mate, and that
result is the one written. An ALT hit is live when no primary-assembly hit of equal or higher
score overlaps it on the read (by at least `mask_level`, half, of the shorter of the two: the
overlap rule primary marking uses). The test is made on the read's own hits after extension and
deduplication, before `--alt-project` lifts or drops anything and before mate rescue, and it
reads the ALT marks as the index lists them, so it also applies under `-j`.

Invariant: **no template is written from an alignment that had a live ALT hit unless it was
aligned without the prune.** A template's seeding, chaining and extension are therefore either
the pruned ones or exactly `--meth-seed-prune=off`'s, so with the insert size pinned by `-I`
every template's records equal those of one of those two runs. (Without `-I` the insert size is
estimated per batch from all its pairs, and the estimate can differ slightly between the runs;
where an automatic `--extend-mate-concordant` window caps chains, as under `--fast`, it also sets
the next batch's window.)
Without a `.alt` nothing is realigned and the output is the prune's, byte-identical to earlier
builds. `BWAMEM3_METH_PRUNE_ALT_REALIGN=off` (or `0`) turns the realign off for A/B; any value
other than `off`, `0`, `on` or `1` warns and leaves it on. `BWAMEM3_METH_SEED_PRUNE_STATS=1`
reports the reads that had a live ALT hit (`alt_fired_reads`) and the reads realigned, those and
their mates (`alt_realigned_reads`), and the extension rounds whose realigned reads took more than
one kernel call (`alt_split_rounds`); its SMEM counts cover the pruned pass only. Other diagnostics
gathered inside seeding and extension, such as the per-read `BWAMEM3_ALT_PROJECT_TRACE` rows and
the `BWAMEM3_DEDUP_STATS` counters, see a realigned read twice: the discarded pruned pass, then
the realign. The trace's projection rows tell the two apart (`pass=initial` or `pass=realign` on
the `begin` row), and the realign's projections have their own 64-read trace budget.

Measured (an EM-seq library, 5.18 M read pairs of up to 75 bases, on hs38DH with its 786 ALT and HLA
contigs listed in `.alt`; Apple M3 Ultra, arm64 NEON tier, Apple clang 21, `-t 16`, three
interleaved runs of each): 14,535 of the 10.37 M reads (0.14%) had a live ALT hit and 24,914
(0.24%) were realigned. Wall 25.8 s with the realign, 25.6 s without it and 33.2 s with
`--meth-seed-prune=off`; user CPU 393.0 s, 390.7 s and 511.3 s (medians; spread within each arm at
most 0.3 s wall and 2.5 s user CPU). With `-I 200,70`, of the 12,027 pairs with a record on an ALT
contig, 11 differ from `--meth-seed-prune=off` in flag, contig, position, MAPQ or CIGAR (1,849
without the realign); 4 differ in where a primary record is placed, all at MAPQ 0 (1,131 without);
and none has a primary record on an ALT contig that `off` places on the primary assembly (97
without). The 11 are outside the invariant: their pruned alignment had no live ALT hit, because it
found no ALT hit at all (5 lack an ALT record `off` writes), or the ALT hit was shadowed or came
from mate rescue. The same data on the same index without the `.alt` gives output byte-identical
to a build without the realign (records and header, `@PG` aside).

## Vendored mimalloc allocator (PR #19)

bwa-mem3 vendors [mimalloc v3.4.5](https://github.com/microsoft/mimalloc) as a
pinned submodule at `ext/mimalloc` and links it into every binary by default
(`USE_MIMALLOC=1`). On Linux, static linkage uses `--whole-archive`; on macOS,
dyld-interposed shared linkage is used.

Keep the pin at v3.4.4 or later: earlier v3 releases segfault at startup on
glibc 2.44 and newer, which calls `free(NULL)` before mimalloc has initialised
(issue #781).

Measured on AWS c7g.4xlarge (Graviton3, 16 threads, 29M 150 bp paired-end
exome-capture reads vs hg38, page cache dropped between iterations):
**−24.5% wall-clock time** (528.6 s → 424.7 s) compared to the same build
with `USE_MIMALLOC=0`. No user-visible interface change; no runtime
configuration required. That comparison predates the v3.4.5 pin (it was made
with an earlier mimalloc). The v3.3.0 → v3.4.5 bump (issue #781) was measured
separately: on a 5M-read WGS slice (HG00096) vs hg38 at `-t 16`, built with
clang 19.1.7, on AWS c6a (AVX2), c7i (AVX-512BW) and c8g (Graviton4, NEON),
the SAM output is byte-identical apart from the `@PG` header line (the
comparison covers every alignment record and the other header lines) and wall
and CPU time are unchanged (within ±0.15%) on all three; peak RSS is +0.4–0.6%
on AVX2, −0.4–0.7% on AVX-512BW and flat on NEON, and bare process start-up is
about 40–80 µs (1–2%) slower on every tier.

`USE_MIMALLOC=0` is a supported best-effort opt-out and is CI-gated on Linux
x86. `bwa-mem3 version` prints the mimalloc version string when it is active.

`bwa-mem3 mem` also sets mimalloc's purge delay to -1 (never return freed pages
to the OS) unless `MIMALLOC_PURGE_DELAY` is set, so the per-batch buffers it
frees and reallocates are not faulted back in on every batch. Alignment output
is byte-identical; the cost is +0.3–0.5 GB peak RSS on human short-read
paired-end WGS, for about −0.5 % wall (Graviton4, neon tier). Other modes and
x86 hosts have not been measured. See
[Memory allocator → Page purging](../user-guide/allocator.md#page-purging-mimalloc_purge_delay).

## `--supp-rep-hard-cap` supplementary MAPQ rescoring (PR #56)

Supplementary alignments for a split read inherit MAPQ from the full-read
scoring pipeline. Competing repetitive chains for the supplementary fragment
are filtered out during full-read chain scoring (`mem_chain_flt`) before
Smith-Waterman, so they never contribute to `sub`/`sub_n`. A supp fragment
landing in a CCATCC repeat that would map equally well to 50+ locations
standalone can therefore carry MAPQ=60 from its primary.

`--supp-rep-hard-cap INT` opts into rescoring: if any seed in a supplementary
alignment's chain has `>=INT` genome occurrences (from the SMEM SA count), the
supplementary MAPQ is forced to 0. Primary alignment MAPQ and coordinates are
unaffected. Default output (no flag) is byte-identical to upstream bwa-mem2.

The SMEM SA-occurrence count is preserved on each seed as `mem_seed_t.n_hits`
and propagated to `mem_alnreg_t.chain_n_hits` during chain-to-alignment
conversion. Typical values for `INT` are 5–20; lower is more aggressive. The
upstream [bwa-mem2#260](https://github.com/bwa-mem2/bwa-mem2/issues/260)
reporter case drops from MAPQ=60 to MAPQ=0 at `--supp-rep-hard-cap 18`.
Closes [issue #46](https://github.com/fg-labs/bwa-mem3/issues/46).

## `--proper-pair-from-emitted` proper-pair `FLAG` source (PR #363)

`--proper-pair-from-emitted` derives the proper-pair bit (`FLAG` `0x2`) from the alignment each record actually carries (`a[which]`) instead of the top-scoring region (`a[0]`). Default off, which is bwa's and bwa-mem2's behavior — both derive the bit from `a[0]` unconditionally, even when the record they emit is `a[which]`.

The option is a deliberate deviation from both upstreams, so it is **incompatible with `--compat`**: supplying both is a hard error — overridable with `--compat-allow-divergent` (unlike `--fast`, which stays a hard error because it is a multi-flag bundle rather than a single divergent knob). It is also inert without a `.alt` sidecar — the two regions coincide unless the read has ALT hits — so on a reference without one, the alignment output is byte-identical either way, excluding the `@PG` record, whose `CL:` field records the command line and therefore always reflects the flag.

This is a correctness-argument item rather than a capability, so the reasoning, the measurement, and the [#17](https://github.com/fg-labs/bwa-mem3/pull/17) → [#362](https://github.com/fg-labs/bwa-mem3/issues/362) history live in [Correctness fixes → Proper-pair flag](correctness.md), with the divergence recorded in [Equivalence](equivalence.md).

## `--fastq-list FILE`: many FASTQs, each with its own read group (PR #1048)

`--fastq-list` aligns every FASTQ (or pair) that a CSV file lists into one output, with one index load and a read group for each row. It reads DRAGEN-style lists (`RGID`, `RGSM`, `Read1File`, `Read2File`) and a `ReadGroup` column with whole `@RG` lines. A row's records are exactly those of `mem -R` on that row alone, in the order of the rows, so nothing about a lane's alignment depends on which other lanes are in the file. Off by default, and positional input is unchanged. See [CLI → mem `--fastq-list`](../cli/mem.md#--fastq-list-file--many-fastqs-each-with-its-own-read-group).

## `--tie-break name`: input-order-independent tie-breaks (PR #767)

When several placements of a read (or pairings of a pair) score the same, bwa, bwa-mem2 and bwa-mem3 pick one by hashing the read's position in the input. The same read can therefore land on a different copy of a repeat when the input is reordered, subset or sharded, so realigning a subset of reads does not reproduce their tied placements from the full run. `--tie-break name` hashes the read name instead, so each read makes the same choice wherever it sits in the input. Scores are unchanged, but the choice it makes can differ from the default's: for a pair, the mates of two equally good pairings can differ in `AS`, MAPQ and the proper-pair flag, and for a split read it decides which segment is primary (and so the supplementary's MAPQ cap) and whether a supplementary is emitted, the same differences two input orders already produce under `index`. The default, `--tie-break index`, is byte-identical to both upstreams, except on `-p` input that mixes pairs and single reads ([#1058](correctness.md#smartpe-template-ids)); `name` is refused by `--compat` (`--compat-allow-divergent` overrides). Paired-end output also needs a fixed insert-size distribution (`-I` or `--insert-size-file`) to be independent of batching; with one, the auto mate window of `--fast` and `--extend-mate-concordant` is fixed for the whole run as well. See [CLI → mem `--tie-break`](../cli/mem.md#--tie-break-str--what-seeds-equal-score-tie-breaks).

## `--alt-project MODE`: ALT haplotypes decide placement (PR #775)

For alignment to a reference with ALT contigs, `--alt-project` places reads from non-reference haplotypes on the primary assembly. ALT-aware mapping keeps a primary-assembly hit primary however well an ALT contig scores, and bwa's `bwa-postalt.js` lifts ALT hits and re-estimates MAPQ across loci but never changes which primary-assembly position is reported, so neither can move a read whose haplotype exists only as an ALT. `--alt-project` lifts alignments to ALT contigs onto the primary assembly through the `.alt` CIGAR before primary marking, pairing and MAPQ, keeps one hit at each locus, and writes a lifted read on the primary assembly, aligned to the primary reference there (`AS` stays the ALT score that placed it, and `XL:Z` names the source ALT). A lifted hit replaces a primary-assembly hit only when it outscores it by more than the read bases it would soft-clip are worth.

`MODE` decides what happens to hits the lift cannot describe. `keep-alt` leaves them on the ALT contig. `primary` drops them before primary marking and pairing, so no `@SQ` line, RNAME, RNEXT, `SA` or `XA` names an ALT contig (only the provenance tags `XL:Z` and `OA:Z` do), and a read left with no hit is written unmapped with `OA:Z` recording its best ALT hit. A dropped lifted hit takes with it what the default writes for the ALT hit (the `pa:f:` tag, its `XA` entry, and any supplementary ALT record with the `SA:Z` tag pointing to it), and `XA` and `HN` on the remaining record can change. `--alt-project-exclude-bed` keeps `.alt` lines that overlap a BED (such as segmental duplications) from lifting; the experimental `--alt-project-min-gap` refuses lifts that do not beat a hit at another locus by a margin.

Default off, and byte-identical by construction when off (`opt->alt_lift` stays NULL, so `mem_alt_project` never runs); refused by `--compat` (`--compat-allow-divergent` overrides) and `-j`. See [CLI → mem `--alt-project`](../cli/mem.md#--alt-project-mode--let-alt-haplotypes-decide-placement) for ordinary-alignment guidance and which hits are lifted and kept.

Both modes also support `--meth`, including default genomic EM-seq with conversion-blind MAPQ. Source candidates are repriced before independent projection/grouping and SE/PE selection; real mate-rescue discoveries join that shadow with their own source and window evidence. The emitted-locus cap only lowers confidence. It is conditioned on discovered/source-deduplicated candidates, not exhaustive mirror-free discovery, independent shadow-anchor rescue or a calibrated posterior. Explicit `--meth-mapq scoring` bypasses the cap, and existing chemistry, collapsed normalization and length policies are unchanged. `AS`/`XS` stay source-earned; target CIGAR/`NM`/literal `MD`/`XM` use the primary reference and final hypothesis. Both `PREFIX` and `PREFIX.meth` use the original `PREFIX.alt`. Native methylation header rules, primary-only dictionary compaction and `XL`/`OA` provenance apply. `--compat` still rejects `--meth` even with the divergence override. See [methylation ALT projection](../cli/mem.md#methylation-alt-projection) for the contract and [validation scope](equivalence.md#methylation-alt-projection).

## `--md {full|short|none}` MD tag form (PR #754)

`--md` chooses the `MD:Z` each mapped record carries. The default, `full`, is the literal `MD` bwa-mem3 has always written, so default output is byte-identical to the previous release. `short` lists only the mismatches `NM` counts: under `--meth` it leaves out the conversions the scoring matrix frees, which shortens `MD` on EM-seq and bisulfite libraries from dozens of entries to the real variants; without `--meth` it equals `full`. `none` writes no `MD`. `short` and `none` are opt-in. `--compat` refuses `--md none`, since both upstreams always write `MD` (`--compat-allow-divergent` overrides). See [CLI → mem `--md`](../cli/mem.md#--md-str--which-md-tag-to-write).

## Shared-memory index: `bwa-mem3 shm` (PR #65)

`bwa-mem3 mem` reloads the FM-index from disk on every invocation. For hg38
the index is ~18 GB; for short alignment jobs (targeted panels, small sample
batches) this load cost dominates runtime and makes per-invocation IOPS the
bottleneck.

PR #65 ports the `bwa shm` command from bwa-mem v1 to bwa-mem3 with strict v1
CLI parity:

```bash
bwa-mem3 shm <index-prefix>    # load index into shared-memory segment once
bwa-mem3 mem <index-prefix> ...  # subsequent runs attach instead of re-reading
bwa-mem3 shm -d                # free every staged segment
```

The two tools' segments are separate: neither attaches, lists or frees the
other's ([#1006](https://github.com/fg-labs/bwa-mem3/pull/1006)). Releases up to
v0.19.0 shared upstream bwa's names; free what one of them staged with its own
`shm -d` before upgrading (see [`shm -d`](../cli/shm.md#-d--destroy-all-segments)).

The index lives in a POSIX shared-memory segment. Multiple `bwa-mem3 mem`
processes on the same host share the same in-memory copy. Closes
[issue #64](https://github.com/fg-labs/bwa-mem3/issues/64).

> **Warning — Restage after re-indexing**
>
> Always run `bwa-mem3 shm -d` (it drops every staged index) before running
> `bwa-mem3 index`, and then re-stage with `bwa-mem3 shm <prefix>`. As a safety
> net, `bwa-mem3 mem` compares a staged segment with the index files on disk
> and, when it sees a difference (for example after the index was rebuilt),
> warns and loads its own copy from disk, so each run pays for the load. The
> comparison samples the index and is not a guarantee: see
> [`shm`](../cli/shm.md#staged-index-checked-against-the-disk).

## `bwa-mem3 shm --meth` (PR #67)

`bwa-mem3 mem --meth <prefix>` locates the `.meth` seed index built by
`bwa-mem3 index --meth <prefix>` automatically. Before PR #67, staging a
methylation index in shared memory required passing the full suffixed seed-index
path to `shm` while continuing to pass the plain prefix to `mem`. The mismatch was
easy to forget, and the failure mode — a run that silently attached the wrong
segment — was difficult to diagnose.

PR #67 adds `--meth` support to `bwa-mem3 shm` so the same plain-prefix
convention works end-to-end:

```bash
bwa-mem3 shm --meth ref.fa       # stages ref.fa.meth.*
bwa-mem3 mem --meth ref.fa ...   # attaches automatically
bwa-mem3 shm -d                  # frees every staged segment
```

## Suffix-array resampling: `shm -u` and `re-sa` (PR #510)

Resolving a seed to a reference coordinate walks the BWT back (LF-mapping) to the
nearest stored suffix-array (SA) sample; the index stores one sample per
`1 << u` rows (default `u = 3`, one in 8). A **denser** table means fewer
LF-walk steps per resolve — faster alignment — at the cost of a larger index and
more resident memory. PR #510 makes that trade-off tunable on an existing index,
two ways, both **byte-identical** to an index built at the target rate with
`index -u` (denser sampling changes only LF-walk step counts, never the resolved
coordinate, except under `--compat=bwa-mem2`, where coordinates can depend on the
sample rate; see [`--compact-occ`](#--compact-occ-compact-occurrence-checkpoints)):

- **`bwa-mem3 shm -u INT [--threads INT]`** synthesises a denser SA table into
  the shared-memory segment at stage time, without rebuilding or touching the
  on-disk index. The added samples are recovered by the same LF-walk the resolver
  uses; the per-sample walks are independent, so `--threads` scales the pass
  near-linearly.
- **`bwa-mem3 re-sa [-u INT] [-t INT] <idxbase>`** persists a resampled SA table
  to disk (in place, atomically), so every later `mem` and `shm` picks up the new
  rate with no flag. It densifies (smaller `-u`) via the same LF-walk or coarsens
  (larger `-u`) by decimating the stored samples; with no `-u` it reports the
  index's current rate.

```bash
bwa-mem3 shm -u 2 --threads 16 ref.fa   # stage a stride-4 table (transient)
bwa-mem3 re-sa -u 2 -t 16 ref.fa        # or make stride-4 permanent on disk
bwa-mem3 re-sa ref.fa                    # report the current SA rate
```

On hg38 (5M-read-pair WGS slice, Graviton4, arm64/NEON tier, 16 threads),
`-u 2` (stride-4, +4 GB) lowers alignment user-CPU by ≈ 2.5 % versus the stock
stride-8 index and is the recommended speed-per-GB operating point; `-u 1`
(stride-2, +12 GB) reaches ≈ 4.2 % where the RAM allows. See
[CLI Reference → re-sa](../cli/re-sa.md) and
[shm → `-u`](../cli/shm.md#-u-int--densify-the-staged-sa-sample-table).

## 1 GB pages for the staged index: `shm --huge-pages`

`/dev/shm` backs a staged index with 2 MB pages at best. `bwa-mem3 shm --huge-pages <idxbase>` stages it on 1 GB pages instead: the index goes into a System V shared memory segment from the host's reserved 1 GB pool, and `mem`, `shm -l` and `shm -d` are used as for any staged index. It is Linux-only and opt-in. The stage fails, staging nothing, when the pages cannot be had (there is no fallback to `/dev/shm`), and it is refused on AMD x86 hosts, where it measured no gain. Alignment records are byte-identical to every other way of loading the index, by construction (the segment holds the same packed bytes). On hg38 with 5M read pairs of WGS at `-t 16` (clang 19, five interleaved runs per arm) against the same index in `/dev/shm` on 2 MB pages, wall time fell 1.7 % on Intel Sapphire Rapids (AVX-512BW) and 0.7 % on Graviton4 (NEON), and did not fall on AMD Zen 4 (AVX-512BW; +0.4 to +0.6 %). These figures are for the default checkpoint layout; the `--compact-occ` and `--low-memory` layouts, which can also be staged on 1 GB pages, have not been measured there. See [CLI → shm `--huge-pages`](../cli/shm.md#--huge-pages--stage-the-index-on-1-gb-huge-pages-linux-opt-in).

## `HN:i` hit count tag (PR #42)

Every primary and supplementary SAM/BAM record now carries an `HN:i:<n>` tag
reporting the number of secondary alignment candidates clustered with that
record under `XA_drop_ratio`. This count is captured before the `-h`/`max_XA_hits` cap
truncates the `XA:Z:` string, so `HN` reports the true number of alternate
loci even when no `XA:Z:` field appears in the record.

This makes it possible to distinguish:

- `HN:i:0` + no `XA:Z:` — genuinely unique mapper.
- `HN:i:N` + `XA:Z:...` (N ≤ `-h`) — multi-mapper with all alternates listed.
- `HN:i:N` + no `XA:Z:` (N > `-h`) — multi-mapper whose alternates were
  suppressed by the cap.

Under `-u` the alternate list is written as `XB:Z:` instead of `XA:Z:`, so read
`XB:Z:` for `XA:Z:` above ([#690](https://github.com/fg-labs/bwa-mem3/pull/690)).

Motivated by [lh3/bwa#438](https://github.com/lh3/bwa/pull/438), which adds
HN to `bwa aln`. HN is emitted in both SAM (`mem_aln2sam`) and BAM
(`mem_aln_to_bam`) paths and is absent when `-a` (`MEM_F_ALL`) is active or
under `--compat=bwa-mem2` and `--compat=bwa-mem` (`--compat=off` keeps it).

## `--bam=LEVEL` direct BAM output (PR #12)

`bwa-mem3 mem --bam` (or `--bam=0` through `--bam=9`) emits BAM directly via
htslib, bypassing the SAM-text-to-BAM conversion round trip that normally
occurs when the output is piped to `samtools view -bS`.

- `--bam` / `--bam=0`: uncompressed BAM (BGZF framing only) — near-zero CPU
  overhead, smaller than SAM text, fast downstream parsing.
- `--bam=1..9`: BGZF deflate at the specified level.
- No flag: SAM text on stdout (default, unchanged).

### `--bam-threads INT` — parallel BGZF compression

*Introduced in [PR #474](https://github.com/fg-labs/bwa-mem3/pull/474).*

For compressed output (`--bam=1..9`) the per-block BGZF deflate is parallelized
across a thread pool (htslib `hts_set_threads`). `--bam-threads` controls the
pool size and **defaults to `max(2, -t/8)` at `--bam=1..3` and `max(4, -t/4)` at
`--bam=4..9`** (integer division; 0 threads when uncompressed): the deflate work
is fixed per output and grows with the level, while alignment gets faster with
more threads, so the pool scales with both to keep compression hidden behind
alignment. Compressed `--bam=N` was already auto-parallelized by the previous
default, the integer `-t/8` (no pool below `-t 8`); [PR #865](https://github.com/fg-labs/bwa-mem3/pull/865)
replaced that rule with the level-aware minimums and scaling above. The `-t/8` default was
measured to remove the write-side bottleneck at high `-t`: **2.29×** (`--bam=6
-t64 --bam-threads=8` vs the serial deflate baseline; mean of 3 timed wall-clock
runs, 45.8 s → 20.0 s, both runs at the same default `-K` batch size so batching is
identical) on a 5M-read WGS slice (HG00096, hg38), Graviton4 (NEON), clang-19. It
left one deflate thread at `-t 8`. On real chr21 read pairs at `-t 8`, measured on
Zen 4 (AVX-512BW) and Graviton4 (NEON) with clang 19 (the record of that run gives
the ratios for the two hosts together, not per host, and not its read count),
`--bam=6` with that one thread ran at 5.9× the wall of SAM output (65 s vs 11 s)
and 4 threads brought it to 1.6×; `--bam=1` went from 1.8× to 1.1× with 2
threads. Hence the level-aware floors. The floors apply below `-t 8` too, so the
default pool can be larger than `-t` (4 deflate threads for `--bam=6 -t 1`); pass
`--bam-threads N` to bound it. The compressed record stream is
**byte-identical** to serial: htslib's ordered thread pool emits BGZF blocks in
dispatch order (the same guarantee `samtools -@` relies on), so records decode
identically and the compressed record bytes match — after excluding the `@PG CL:`
line, which records the `--bam-threads` value and therefore differs between a
serial and an explicit-thread invocation. `--bam-threads` shapes only `--bam`
output: a positive value on SAM output (no `--bam`) is inert and prints a one-line
`WARNING:`. Pass `--bam-threads N` to override (accepted range `[0, MAX_THREADS]`;
an out-of-range or malformed value is rejected with a parse error, not clamped), or
`--bam-threads 0` to force the previous single-threaded deflate.

### Uncompressed BAM and `--meth` SAM output are no longer synced

*Changed in [PR #865](https://github.com/fg-labs/bwa-mem3/pull/865).*

Uncompressed BAM (`--bam=0`, with or without `--meth`) and `--meth` SAM output
are no longer `fdatasync()`ed: earlier releases wrote them through htslib, which
syncs a file output as it closes it, so the run ended only once the whole file
was on disk. They are now written like plain SAM output, which bwa-mem3 (like bwa
and bwa-mem2) never synced: the run ends when the data is with the operating
system, and an error the system hits writing it back to disk after the run is no
longer reported. Compressed BAM (`--bam=1` and up, with or without `--meth`) is
still synced. If the file must be on disk before the next step, run `sync` after
the run; see [Output → Output format](../user-guide/output.md#output-format).

The implementation adds `src/bam_writer.{h,cpp}`, a new module that converts
`mem_aln_t` to `bam1_t` via `mem_aln_to_bam`. htslib v1.21 is pulled in as a
submodule at `ext/htslib`. On the bwameth.py example fixture (92,961 records),
`samtools view` of `--bam` output vs SAM text produces a zero-line diff across
all 11 SAM columns and all aux tags. See
[Best Practices → Output format](../best-practices/output-format.md) for the
recommended pipeline.

## `--smem-dedup` SMEM deduplication

`--smem-dedup` opts into removing fully-identical duplicate SMEM seeds before SA
expansion. Off by default → output byte-identical to baseline. When enabled,
duplicate SMEMs (same `rid`, query span `[m,n)`, SA interval `[k,l)` of size `s`) that
appear adjacent in the sorted SMEM array are compacted in O(n) with no
allocation.

Duplicate SMEMs arise because the FM-index is a B-tree and can contain duplicate
keys, particularly in repeat-dense regions. On 50 k WGS reads vs hg38, roughly
10 % fewer SA lookups are performed with `--smem-dedup` active. The wall-clock
impact on an arm64 host is ~1–2 % (seeding is a fraction of total runtime);
on x86 workloads where SA expansion is a larger share the gain is correspondingly
larger.

The accuracy impact is small and bounded: only reads that carried duplicate SMEMs
can be affected, and only if the deduplication changes which chain wins. On the
50 k validation set, 2 reads (0.004 %) differed — one XS tag update on a MAPQ-60
read (primary coordinates unchanged) and one equal-score MAPQ-0 tie-break shift.
Zero uniquely-mapped reads changed. See the [root cause
analysis](https://github.com/fg-labs/bwa-mem3/pull/187) for the full characterization.

> **Not byte-identical**
>
> Do not enable in pipelines that compare output to a bwa-mem2 or bwa-mem3
> baseline. The changes are benign and bounded, but they are real SAM changes.

## `--dedup` extension-DP job deduplication

`--dedup STR` scores each distinct extension Smith-Waterman job once per batch and
copies the result to every identical job, instead of re-running the kernel on
duplicates. Unlike `--smem-dedup`, this preserves **byte-identical alignment
records in every mode**; headers such as `@PG` (which embed argv) are outside this
guarantee. The duplicates would have produced the same score, so collapsing them
changes only how much kernel work runs, never the alignment output. It accepts
three values:

- `off` — always run the kernel on every job (the pre-feature behavior).
- `on` — always dedup identical `(query, target, h0)` jobs within each batch.
- `auto` — measure the net benefit at runtime (the bookkeeping dedup adds versus
  the kernel time it removes), latch ON or OFF from the measured sign, and
  periodically re-probe.

The default is **`auto`** on every architecture. On a 5M-pair WGS sample (hg38,
`-t 16`), forced on versus off, dedup cut wall time 1.6% on Graviton 4 (measured
before the in-place scoring, every-byte fingerprint and open table). On x86
(clang 19, `--compat=bwa-mem2`, 4–8 interleaved runs per cell with an off-versus-off
control, output identical; Sapphire Rapids, Zen 3, Zen 4 at AVX2 and AVX-512) `auto` latches on for WGS,
where it is within noise to 0.7% faster than `off` (0.7% less CPU on Sapphire
Rapids single-end), and on a low-duplicate input (chr21 real reads) it latches off
within the first 24 batches, so it avoids the ~1% that forcing dedup on costs
there. `off` and `on` remain available. Alignment records are byte-identical in
every mode (headers excluded).

Any `--dedup` value other than `off`/`on`/`auto` — including an empty `--dedup=` —
is rejected with a non-zero exit. An explicit `--dedup` value takes precedence over
`BWAMEM3_DEDUP`.

Three env knobs (env-only, no CLI flag) set the mode and tune the `auto`
controller. The two numeric ones are full-string parsed: a malformed or out-of-range value is fatal, and trailing
non-numeric junk (`2x`, `12M`) is rejected rather than accepted as a numeric prefix.

- `BWAMEM3_DEDUP` — override the mode (`off`/`on`/`auto`); same values as the flag.
  An unrecognized or empty value prints a warning and the default (`auto`)
  applies. It is the only mode knob that warns: a bad `BWAMEM3_DEDUP_READS` or
  `BWA3_KS_DEDUP` still exits.
- `BWAMEM3_DEDUP_Z` — the z-score confidence threshold for latching and for
  confirming a re-probe (a number > 0). Reversing an existing latch needs a
  higher bar, `BWAMEM3_DEDUP_Z + 1`, so noise near break-even cannot flap the
  decision.
- `BWAMEM3_DEDUP_REPROBE` — re-probe cadence in jobs (a non-negative integer;
  `0` disables re-probing).

## `--dedup-reads` whole-read-pair memoization

`--dedup-reads STR` aligns each **distinct read-pair** once within a chunk and
reuses the result for byte-identical duplicate pairs, instead of running the full
seed → chain → extend pipeline on every duplicate. Where `--dedup` collapses
identical *extension jobs* (a fine-grained slice), this collapses identical whole
*read-pairs* (a coarse slice) — useful on high-duplication library preps such as
amplicon/UMI panels, and near-inert on WGS/exome where exact-duplicate pairs are
rare. Like `--dedup`, it preserves **byte-identical alignment records in every
mode**: a duplicate replays the per-read SAM stage (pairing, MAPQ, tie-break,
QNAME/QUAL) over the representative's alignment, so nothing position-dependent is
copied. This is a by-construction invariant, verified by an in-repo regression
(`test/regression/dedup_reads_byte_identity.sh`) that asserts `off`==`on`==`auto`
on dup-rich, low-dup, and N+lowercase phix-derived PE reads, single- and
multi-threaded, on one host/binary — not a cross-host or cross-tier measurement.
It also applies under `--meth` (paired-end): there a pair is a duplicate only when
both mates' **original** (unconverted) bases and read numbers match, because
extension scores the original read rather than the C→T / G→A projection used for
seeding; the same regression covers `--meth-scoring collapsed` and `genomic`,
including pairs whose projected bases match but whose original bases do not.
`--meth` together with `--alt-project` is not memoized: there each read keeps its
own pre-projection ALT source regions for pairing, which a duplicate would not
get, so those runs align every pair (`test/regression/meth_alt_project.sh` checks
that no pair enters the pre-pass).
It accepts three values:

- `off` — always align every pair (the pre-feature behavior).
- `on` — always memoize identical pairs within a chunk.
- `auto` — **the default**: measure the duplicate rate and the net benefit at
  runtime (align work avoided versus fingerprint/copy overhead), latch ON or OFF
  from the measured sign, and periodically re-probe. Alignment records stay
  byte-identical either way.
  Under `--meth`, `auto` instead memoizes a chunk when at least 2% of its pairs
  are duplicates (EM-seq libraries run about 3% within a chunk; a methylation
  run has too few chunks for the measured A/B to settle).
  With or without `--meth`, a chunk with under 0.5% duplicate pairs is never
  memoized and does not feed the A/B (WGS chunks carry well under 0.1%), and
  `auto` then skips the duplicate search for the next re-probe period
  (`BWAMEM3_DEDUP_READS_REPROBE` pairs; at `0`, for the rest of the run).
  A skipped chunk aligns every pair, so its pairs count as unique in the stats
  line below, whose duplicate rate then reads low.

The dedup window is one align invocation (the `-K` chunk): duplicates are
collapsed within a chunk only, because the alignment result depends on chunk-scoped
insert-size state (`mem_pestat`) that is constant within a chunk but varies across
chunks — so cross-chunk reuse would not be byte-identical.

Any value other than `off`/`on`/`auto` — including an empty `--dedup-reads=` — is
rejected with a non-zero exit; there is no silent fallback. An explicit
`--dedup-reads` value takes precedence over `BWAMEM3_DEDUP_READS`. Three expert env
knobs tune the `auto` controller (env-only, full-string parsed, malformed values
fatal): `BWAMEM3_DEDUP_READS` (override the mode), `BWAMEM3_DEDUP_READS_Z` (z-score
latch threshold, > 0; reversing a latch needs `+ 1`), and
`BWAMEM3_DEDUP_READS_REPROBE` (re-probe cadence in read-pairs; `0` disables).
`BWAMEM3_DEDUP_READS_STATS=1` dumps the duplicate rate, the final latch state and
how many chunks were memoized (`armed_chunks=<memoized>/<chunks>`) at exit; a run that ends on an error raised while aligning does not print them ([`mem`](../cli/mem.md#read-inputs)). `BWAMEM3_DEDUP_READS_VERIFY=1` is a correctness diagnostic: it aligns
duplicate pairs normally (no work is skipped) and asserts each duplicate's
alignment regions match its representative's field-by-field, aborting on any
divergence — the position-invariance guarantee, checked on real data. It compares
on every chunk with duplicates, memoized or not (auto below its duplicate floor,
latched off, or mode `off`), and the stats line then adds `verified=<pairs>`.
`BWAMEM3_DEDUP_READS_CHECK_BASES=1` is a second diagnostic, for the armed path
itself: before copying a representative's regions to a duplicate, it asserts the
two reads' 2-bit encoded bases are identical, aborting on any difference — so each
read is shown to be converted exactly once, which SAM output cannot show.

## `--ks-dedup` cross-read SA-interval deduplication

`--ks-dedup STR` resolves each **distinct suffix-array interval** `(k, s)` once per
SA-resolve chunk and copies the resolved coordinates to every read that repeats
it, instead of re-walking the FM-index (the LF-walks) for each occurrence. SA
resolution is a pure function of `(k, s, max_occ)` — an interval always expands to
the same coordinates in the same order — so different reads in one chunk that carry
the same `(k, s)` (shared repeats and common k-mers) resolve identically. Where
`--dedup` collapses identical *extension jobs* and `--dedup-reads` collapses
identical *read-pairs*, this collapses identical *SA-interval walks*, a lower-level
slice on the seeding side. Like both siblings it preserves **byte-identical
alignment records in every mode**: a duplicate interval would have produced exactly
these coordinates in exactly this order, so copying the representative's slot-run is
a by-construction identity, verified by an in-repo regression
(`test/regression/ks_dedup_byte_identity.sh`) that asserts `off`==`on`==`auto` on a
dup-rich and a low-dup fixture, single- and multi-threaded, on the canonical
`Linux x86_64 AVX2` CI configuration — not a cross-host or cross-tier measurement. It accepts
three values:

- `off` — always walk every interval (the pre-feature behavior).
- `on` — always dedup identical `(k, s)` intervals within each SA-resolve chunk.
- `auto` — **the default**: measure the net benefit at runtime (the per-chunk
  bookkeeping and copy versus the LF-walk time removed, at the chunk's measured
  per-position resolve rate), latch ON or OFF from the measured sign, and
  periodically re-probe. Because the default is `auto`, dedup can run without any
  flag; alignment records stay byte-identical either way.

Any value other than `off`/`on`/`auto` — including an empty `--ks-dedup=` — is
rejected with a non-zero exit; there is no silent fallback. An explicit `--ks-dedup`
value takes precedence over `BWA3_KS_DEDUP`. Three expert env knobs tune the `auto`
controller (env-only, full-string parsed, malformed values fatal): `BWA3_KS_DEDUP`
(override the mode), `BWA3_KS_DEDUP_Z` (z-score latch threshold, a number `> 0`;
reversing an existing latch needs a higher bar, `BWA3_KS_DEDUP_Z + 1`, so noise near
break-even cannot flap the decision), and `BWA3_KS_DEDUP_REPROBE` (re-probe cadence
in resolved positions; `0` disables re-probing). `BWA3_KS_DEDUP_STATS=1` dumps the
distinct-vs-total resolved-position counts and the saved fraction at exit; a run
that ends on an error raised while aligning does not print them
([`mem`](../cli/mem.md#read-inputs)).

## `--min-ext-len` short-seed extension filter

`--min-ext-len INT` opts into skipping banded Smith-Waterman extension of short
seeds (< `INT` bp) **that sit in a chain with a longer anchor seed** — the
anchor's extension already covers them, so their own extension is redundant. Off
by default (`0`) → output byte-identical to baseline.

Smith-Waterman extension is ~60 % of `bwa-mem3 mem` CPU, and almost all of it is
spent on short seeds: seeds ≤40 bp hold roughly **90 % of all banded-SW cells**
yet are ~99 % wasted, because long seeds already resolve via the ungapped
fast-path at near-zero cost. The filter drops those redundant short seeds before
extension (`mem_chain_drop_short_seeds`, a stable in-place compaction of each
chain's seeds, called from `mem_flt_chained_seeds` in `src/bwamem.cpp`), so their
extension never runs while seeding and chaining are untouched.

**Recall-safe by construction.** A chain whose seeds are *all* short is left
intact — dropping its only evidence would unmap the read — so the filter never
empties a chain. (An earlier version dropped every short seed unconditionally,
which silently unmapped low-mappability reads: a 151 bp low-mappability sample
lost 63 % of its mappings. The anchor guard fixes this; it is a strict recall
improvement that can reduce work but never lose a read.)

Measured single-thread on hg38 (HG002 1M PE WGS, non-emptying filter):

- **~10 % lower `main_mem` CPU at `--min-ext-len 30` (−9.5 % measured), with no
  recall loss** — mapped count is identical to default (99.75 %). ~0.10 % of
  reads change locus (down from ~0.40 % under the old emptying filter), confined
  to the low-confidence tail; ~0.005 % of reads change at MAPQ ≥ 60.
- **Higher thresholds no longer cliff:** mapped count and ~0.10 % divergence hold
  flat across `30`–`50`, because all-short chains are now protected.
- The previously-documented high-error F1 cliff and the cross-architecture speed
  figures were measured under the *emptying* behavior; both need a fresh
  [benchmark](../performance/benchmarks.md) run under the
  non-emptying filter. Indels and structural variants were never a
  contraindication (an indel leaves two still-long exact segments the fast-path
  handles).

`30` is the recommended opt-in value. Because the speedup thins the extension
stage — not seeding — the wall-clock gain is smaller than the cell-count
reduction suggests (seeding, which the filter does not touch, dominates runtime).
See
[CLI → mem `--min-ext-len`](../cli/mem.md#--min-ext-len-int--skip-smith-waterman-extension-of-short-seeds)
and
[Settings profiles](../best-practices/settings-profiles.md#short-seed-extension---min-ext-len-30)
for the recommended operating point.

---

## `--rescue-skip` drop hopeless mate rescues

`--rescue-skip` opts into declining a mate rescue outright when the best anchor
diagonal clears neither an absolute vote floor nor a fraction of the distinct
K-mers the anchor index holds for the query — a speed/recall trade rather than a
byte-identical change. **Off by default**, and **not part of [`--fast`](../cli/mem.md#--fast--speed-preset-opt-in-not-byte-identical)**;
`--fast` does not set `--rescue-kmer` either (outside `--meth-context cpg`), so the combination needs it spelled
out (`--fast --rescue-kmer --rescue-skip`), and the `--fast` audit line then names
both. It changes which reads map — a read the full-window SW would have
rescued can now stay unmapped — so it is opt-in and **not byte-identical** when
enabled.

The flag takes an *optional* `true|false` argument, mirroring the
`--rescue-kmer[=K]` idiom:

- Bare `--rescue-skip` or `--rescue-skip=true` **enables** it.
- `--rescue-skip=false` is the explicit **opt-out** (the default behavior).
- Only `true|false` are accepted — any other value is a hard error.
- The value must be attached with `=`. A space-separated `--rescue-skip false`
  orphans `false` into a positional argument and is reported with a diagnostic
  pointing at the `=` form, rather than silently enabling the skip.

When enabled, it **requires `--rescue-kmer`**: the decision reuses that anchor
scan, so `--rescue-skip` (or `--rescue-skip=true`) with `--rescue-kmer=0` is
rejected rather than silently ignored. `--rescue-skip=false` needs no anchor scan
and so carries no such requirement.

See [CLI → mem `--rescue-skip`](../cli/mem.md#--rescue-skip--drop-hopeless-mate-rescues-opt-in-not-byte-identical)
for the full speed/recall characterization.

---

## `--max-rescue-window` skip mate rescue over long windows

`--max-rescue-window INT` skips each mate rescue whose reference window, the orientation's
proper-pair insert-size range plus the mate's length before clipping to the contig, is longer than
`INT` bases. It was added for paired reads whose inferred insert-size range is tens of kilobases
wide, such as the centromeric-satellite pairs of
[#810](https://github.com/fg-labs/bwa-mem3/issues/810) (an RF bound of 34 kb), where every rescue
in that orientation aligns the mate against a window that long. Insert-size inference and the
proper-pair bounds are unchanged. A skipped rescue counts as one that found nothing, so a mate
only it would have placed stays unmapped, and the pairing, flags and MAPQ that would have used
that placement change with it. **Off by default** (`0`, no cap,
byte-identical to a run without the option, excluding `@PG`); a nonzero cap **can change output**,
but leaves output excluding `@PG` unchanged if every window fits. `--compat` refuses any nonzero
cap unless `--compat-allow-divergent`, even when no window exceeds it.

See [CLI → mem `--max-rescue-window`](../cli/mem.md#--max-rescue-window-int--skip-mate-rescue-over-long-windows-opt-in-not-byte-identical)
for how the window is measured.

---

## `--seed-order` seed reordering before chaining

`--seed-order <mode>` reorders each read's SA-resolved seeds before chaining. The default
`off` preserves byte-identical output. The recommended opt-in mode is `local-longest`,
which sorts seeds by decreasing length so the longest seed anchors its chain first and
absorbs contained shorter seeds — those sub-seeds then never reach banded Smith-Waterman.

```bash
bwa-mem3 mem --seed-order local-longest -t 16 ref.fa R1.fq.gz R2.fq.gz | samtools sort -@ 4 -o out.bam -
```

Measured on 50,000 real WGS reads (1000 Genomes HG00096, hg38), `local-longest` reduces
extended seeds by ~8.9 % (absorbed fraction increases from 38.2 % to 43.7 %). Since
Smith-Waterman extension is typically the dominant per-read cost in `bwa-mem3 mem`, this
translates to a meaningful throughput gain on extension-heavy workloads.

`--seed-order local-longest` is **not byte-identical** to the default — it can shift
secondary alignments, `XA:Z:`, `XS:i`, `HN:i`, and a small number of primaries. Accuracy
is flat on easy simulated data (holodeck, F1 ~94.4 %; no regression vs `off`), but
hard-data F1 validation on divergent/indel-rich reads and GIAB benchmarks is not yet
complete. For that reason, all non-`off` modes are opt-in only and the default stays `off`.

See [Optimization checklist → Reorder seeds longest-first](../best-practices/optimization-checklist.md#6-reorder-seeds-longest-first---seed-order-local-longest) and [Equivalence → Seed ordering](equivalence.md#seed-ordering---seed-order-opt-in) for full details.

## `--huge-pages` 1 GB huge pages for the index

`--huge-pages` (Linux, off by default) maps the FM-index occurrence table on
explicit **1 GB huge pages** (`mmap` with `MAP_HUGETLB`) to cut data-TLB page
walks on the random Occ lookups that dominate seeding; the suffix-array samples
stay on the default pages. The pages are faulted in over several threads before
the table is read into them, so the readers only copy. Index load time with the
flag is not characterized.

It is **safe by default**: when the host's 1 GB pool is missing or has too few
free pages, a process limit (`RLIMIT_AS`, `vm.max_map_count`) refuses the
mapping, the kernel is older than 5.14 (no `MADV_POPULATE_WRITE` to fault the
pages in), or the host is not Linux, the table uses the default pages and a
one-line `[M::]` note says so. A table of 512 MiB or less (a small genome) stays
on the default pages. The pages must be pre-reserved
on the host (`nr_hugepages`); transparent huge pages (2 MB) alone are not
equivalent.

The **alignment records are byte-identical** — page size does not change
alignments; only the `@PG` record differs, since its `CL:` field records the
`--huge-pages` flag on the command line. On hg38 WGS (5 M pairs), `-t 16`, warm page cache, x86-64 AVX-512BW and AVX2, it measured about 0.7 % faster on Intel Sapphire Rapids and within run-to-run noise on two AMD Zen 4 instances (one other measured 0.6-1.1 % slower); measure on your own host before relying on it (see [Measured effect](../user-guide/allocator.md#measured-effect)).

See [Memory allocator → Large pages for the index](../user-guide/allocator.md#large-pages-for-the-index-linux-deployment-lever)
and [Optimization checklist → Reserve 1 GB huge pages](../best-practices/optimization-checklist.md#8-reserve-1-gb-huge-pages-for-the-index-linux-opt-in)
for reservation and verification.

## `--compact-occ` compact occurrence checkpoints

*Introduced in [PR #830](https://github.com/fg-labs/bwa-mem3/pull/830); shared-memory
staging and staged-layout selection are added in
[PR #831](https://github.com/fg-labs/bwa-mem3/pull/831).*

**Off by default.** `mem --compact-occ` converts the FM-index occurrence
checkpoints from the on-disk 64-byte records to a 32-byte layout while loading.
The index files do not change. The design contract is **byte-identical alignment
records** to the default layout for the same reads and run settings when both
runs use the same suffix-array sampling (the `--compat=bwa-mem2` exception is
below): the compact layout losslessly represents the same counts and bases,
including sentinel handling. Only the `@PG` `CL:` field differs because it
records the flag.
See [`mem` → `--compact-occ`](../cli/mem.md#--compact-occ--hold-the-occurrence-checkpoints-in-half-the-memory-opt-in)
for the loading contract and the scope of the retained macOS arm64 correctness
run (NEON runtime, clang 21.0.0). That fixture-based evidence is not exhaustive
validation across inputs, hosts or SIMD tiers. PR #830 records historical
performance comparisons, whose runtime SIMD tiers were not stamped.
This halves checkpoint-record storage, not the whole index or peak RSS; it is a
memory/runtime trade-off, not a universal speedup.

`BWA3_COMPACT_OCC` selects the same disk layout without changing `@PG`. Only the
first character is parsed: a value starting with `1` enables it; unset, empty,
or a value starting with `0` leaves it off. Any other first character (for
example `yes` or `false`) produces a warning once per process and is ignored.
Thus `1x` enables it and `0x` leaves it off; this is not full-string boolean
parsing. The explicit `--compact-occ` flag enables the compact disk layout
regardless of the variable. `mem` reads and validates the variable even with
the flag present, so malformed values still produce the warning. A valid
value starting with `0` explicitly requests the default layout; unset, empty
or invalid values do not make an explicit request. Only `mem` reads the
variable: `index`, `shm` and the seed facade use their explicitly selected layout.

The flag and variable choose the layout of an index loaded from disk. `mem`
attaches an index staged in shared memory in the layout it holds, even when it
was asked for another layout. [`shm --compact-occ`](../cli/shm.md#--compact-occ--stage-the-compact-checkpoint-layout)
stages the compact one. `mem` prints a `[W::]` mismatch/restage warning when an
explicit request differs from the stage, or an informational line when a compact
stage is attached without an explicit layout request. Alignment records are
unchanged by that selection; attaching avoids a second private index load.

The seeding facade for external consumers (`src/fmi_seed_api.h`) does not read
`BWA3_COMPACT_OCC`: `fmi_seed_open` always loads the default layout, so
`fmi_seed_cp_occ()` is never NULL on its handle. A consumer opts in to the compact
layout with `fmi_seed_open_layout(prefix, FMI_SEED_LAYOUT_COMPACT)`, new in
`FMI_SEED_API_VERSION` 2 with `fmi_seed_cp_occ_planes` and `fmi_seed_cp_count_base`.
Unlike `mem`, the facade keeps the layout it was asked for: it attaches an index
staged in shared memory only when the stage holds that layout, and otherwise loads
the index from disk, next to the stage, with a `[W::bwa_shm_attach]` line.

Under `--compat=bwa-mem2`, an LF walk reaching an unsampled sentinel drops its
accumulated offset, so coordinates can depend on the suffix-array sample rate.
A run attached to a denser table staged with `shm -u` may stop the walk at a
sample, while a run that loads the sparser disk table (with no index staged)
does not, so their coordinates can differ when the sample rates differ. This is
existing sample-rate behavior and does not depend on the checkpoint layout:
`mem --compact-occ` attaches a staged default-layout index, `-u` table included,
like a default run, also under `--compat=bwa-mem2`, so the option alone does not
select the disk table.

`FMI_SEED_API_VERSION` 3 ([PR #845](https://github.com/fg-labs/bwa-mem3/pull/845))
shrinks the facade's `SMEM` record from 48 to 32 bytes,
two to a cache line, which is the record the seeding passes write, sort and hand
to SA resolution. The match offsets `m`, `n` and the interval `l`, `s` keep their
fields; `k` and the read id share one word, `k_rid`, read with `smem_k()` and
`smem_rid()` and written with `smem_k_rid()` (k in the low 40 bits: no BWT
`load_index` accepts has more rows; the read id in the 24 above it). The `info`
field is gone: bwa-mem3's seeding keeps its unique-match SA tag in `l`, which
after seeding only the aligner's own SA-resolution path reads (it writes a tagged
match's coordinate without walking to a sampled row); an `l` without the tag is
ignored. `fmi_seed_sa_prefetch` reads only `k_rid` and `s`, so a consumer sets
those and may leave `l` 0. Its link symbol is now
`fmi_seed_sa_prefetch_v3` (the header maps the name), so a consumer built
against a version 2 header fails to link rather than reading 48-byte records as
32-byte ones; rebuild it against this header. Alignment output is unchanged by
design: the seeding passes compute the same values and only the record's layout
changes. It was measured identical (SAM records, headers aside) on chr21, E. coli
and phiX, default and `--compact-occ` layouts and with `--meth`, on an arm64 macOS
build (NEON), and on a 5M-pair hg38 WGS slice (HG00096, paired-end and
single-end, default layout) on AMD Zen 4 (AVX-512BW and forced AVX2), AMD Zen 3
(AVX2), Intel Sapphire Rapids (AVX-512BW) and AWS Graviton4 (arm64, NEON).

## `--low-memory` text-sampled suffix array

*Introduced in [PR #846](https://github.com/fg-labs/bwa-mem3/pull/846), with the
`tsa16` subcommand, `index --low-memory` and `shm --low-memory`.*

**Off by default.** `mem --low-memory` (or `BWA3_LOW_MEMORY=1`) is `--compact-occ`
plus a text-sampled suffix array: the suffix-array values of the rows whose value is
a multiple of 16, read from `<idxbase>.tsa16`, in place of the index file's row
samples, which are then not loaded (on hg38, about 1.8 GB in memory in place of
about 3.3 GB). The compact checkpoints read their counts once per 128 rows in this
mode, so the marks that say which rows are sampled take no memory of their own. The
design contract is **byte-identical alignment records** to the default and the
`--compact-occ` layouts, with and without `--compat=bwa-mem2`, `@PG` `CL:` excepted,
when both runs use the same suffix-array sampling (under `--compat=bwa-mem2`, a run
attached to a denser table staged with `shm -u` can report other coordinates).
See [`mem` → `--low-memory`](../cli/mem.md#--low-memory--the-smallest-memory-index-opt-in)
for the scope of the retained macOS arm64 correctness run (NEON runtime, Apple
clang 21); that fixture-based evidence is not exhaustive validation across inputs,
hosts or SIMD tiers. It is a memory/runtime trade-off, not a speedup.

`<idxbase>.tsa16` is written by [`bwa-mem3 tsa16`](../cli/tsa16.md) from an existing
index or by [`index --low-memory`](../cli/index-cmd.md#--low-memory--also-write-idxbasetsa16).
It is bound to its index (checkpoint fingerprint and a hash of the whole
`<idxbase>.pac`); `mem --low-memory` exits with an error naming the command that
builds it when the file is missing, truncated or stale. An index where a base occurs
2^32 times or more is refused, which includes the `--meth` seed index of a
human-scale genome, so `mem --meth --low-memory` is not available there; the refusal
says what to use instead (see [Running in low memory](../low-memory.md#methylation-runs-on-a-human-scale-genome)).

`BWA3_LOW_MEMORY` follows `BWA3_COMPACT_OCC`'s parsing (first character `1` on,
`0` leaves the mode off without overriding `--compact-occ` or `BWA3_COMPACT_OCC=1`,
anything else warned about once and ignored), and `BWA3_LOW_MEMORY=1` takes
precedence over `--compact-occ` and `BWA3_COMPACT_OCC=1`. Only `mem` reads it. As with `--compact-occ`, the flag and
the variable choose the layout of a disk load; `mem` attaches a staged index in the
layout it holds (`shm --low-memory` stages this one), with a `[W::]` line when
another layout was requested. `shm --huge-pages` stages it on 1 GB pages too, as it
does the `--compact-occ` layout (see
[CLI → shm `--huge-pages`](../cli/shm.md#--huge-pages--stage-the-index-on-1-gb-huge-pages-linux-opt-in)).

## Certified adaptive extension band (default on; `--no-band-cert` to disable)

By default, `bwa-mem3 mem` now runs the banded Smith-Waterman **seed extension**
with a *certified adaptive band*: instead of opening every extension at the full
band width `opt->w` and doubling on retry, it first scores each pair at a narrow
probe band and **finalizes only the pairs it can prove are already optimal there**.
Every pair it cannot prove falls through to the exact full-width ceiling ladder
(`[opt->w, 2·opt->w, 4·opt->w, 8·opt->w]`) and is scored identically to the
non-adaptive path.

The narrow probe runs on the scalar and 16-bit extension kernels. The 8-bit kernel
(`BSW_TIER_8`) is deliberately excluded: it serves short reads whose band already
fits its `BSW8_MAX_W` ceiling, so it opens at `opt->w` and runs the standard ladder
— there is no narrow-band win to reclaim there.

**The alignment records are byte-identical to a full-width extension** (the `@PG`
`CL:` command line excepted) — this is a default behavior change to the
*internals* of extension, not to any emitted alignment field. The
proof is per pair: a gapped alignment that reaches diagonal offset `d` costs at
least `o_min + d·e_min` in gap penalty, so its best possible score is bounded by
`h0 + min_len·a − o_min − d·e_min`. That bound can tie or beat the achieved
score only for offsets up to a computable `d_max`; if the probe band already
covers every such offset, no tying-or-better alignment exists beyond it, and the
narrow result equals the full-width result — score, query-end score, and
coordinates alike. A pair is finalized narrow only when that certificate holds
**and** it reaches the query end within the clip penalty of its local maximum, so
the clip-vs-extend decision cannot flip when the band widens. The certificate is
anchored on the achieved score *minus the clip penalty*, which makes the query-end
score, its coordinate, and the clip decision band-invariant too — not just the
local maximum.

The certificate bounds the optimal *score*; it does not bound the extension
kernel's early-termination heuristics (the z-drop and all-zero-row breaks and the
band-edge shrink), which read cells a narrow and a full-width run can compute
differently. Those heuristics stay quiescent across a conservative parameter
envelope — a large enough `-d`/z-drop relative to the certifiable band, clip
penalties below a single gap's cost, and a scoring matrix whose entries do not
exceed the match reward. **Outside that envelope the certified band is disabled
automatically and the exact full-width ladder runs instead**, so output is
byte-identical for any `-d`/`-L`/`-O`/`-E`/`-A`/`-B`. Default parameters are inside
the envelope, so a plain run always takes the fast path.

This differs from **`--adaptive-band`** (below / in the divergence catalog), which
is an *aggressive, opt-in, not byte-identical* narrowing that trades exactness for
more speed. The certified band is the opposite trade: full exactness, a smaller
but free speedup.

```bash
bwa-mem3 mem ref.fa R1.fq R2.fq              # certified adaptive band (default)
bwa-mem3 mem --no-band-cert ref.fa R1.fq R2.fq   # full-width exact ladder, byte-identical, slower
```

On the default preset, pass **`--no-band-cert`** to disable certification and run
the full-width ladder for every pair. The alignment records are byte-identical either
way (the `@PG` `CL:` command line excepted); the flag exists as an escape hatch and
as an A/B handle for the byte-identity regression test. It scopes to the default
preset only: `--no-band-cert` clears `band_cert` but does not reset `band_start`, so
under `--adaptive-band` or `--fast` the aggressive band is already in force (the
certificate off) and `--no-band-cert` is a no-op there — use **`--no-adaptive-band`**
when you need exact full-width extension alongside an aggressive preset. Measured effect: ~3 %
whole-aligner wall on a 5 M-read WGS slice (HG00096, hg38), measured on an
**Apple M2 Max** (MacBook Pro 14″, `Mac14,6`; arm64 / NEON tier), clang, 16
threads — a single-host, single-config measurement, not a cross-architecture or
cross-thread claim. `--fast` and `--adaptive-band` turn the
certificate off (they select the aggressive band instead); `--meth` also runs the
exact full-width ladder (the certificate is a non-meth optimization).

## `--compat-allow-divergent` force a bwa-mem3 lever under `--compat`

`--compat=<target>` is a byte-identity contract, so it rejects any bwa-mem3-only lever that changes
alignments or MAPQ — the upstream has no such knob and cannot reproduce the output at any setting.
`--compat-allow-divergent` downgrades that refusal to a warning (naming the offending flags) and
proceeds: the user keeps the target's output *conventions* (tag/header shaping) with a lever
engaged, but the output is then **not** byte-identical to the target (the `@PG` `CL:` record already
records which flags ran). Default off; no effect without `--compat`.

It deliberately does **not** relax `--fast` or `--meth`: those are category errors, not
divergences — `--fast` is an opaque multi-flag bundle, and no target has a bisulfite mode, so
"byte-identical to X under `--meth`" is undefined rather than merely violated. The full reject list
and the shared-knob rule live in [Equivalence](equivalence.md) and [Alignment modes](modes.md).

## Missing read inputs are reported before the index load ([#645](https://github.com/fg-labs/bwa-mem3/pull/645))

bwa-mem2 opens the read inputs only after loading the index, so a mistyped read
path costs a full index load (minutes on a large reference) before
`fail to open file` appears. Before the load, `bwa-mem3 mem` uses `stat()` to
reject confirmed missing paths (`ENOENT`/`ENOTDIR`) and directories. Other
metadata errors, including permission errors and overflow, do not prove that
open/read will fail and are deferred to the existing open/read path after the
index load.

For a confirmed missing path the message and exit status are unchanged;
only the timing changes, and with it which error is reported first:

- With both the index and an input missing, the input error now appears (for
  `--meth`, before the missing seed index too).
- If R1 cannot be opened and R2 is confirmed missing, R2 is now reported first.
- An input confirmed missing before the load is rejected even if it would be
  created during the load.

A directory input is the one case whose message changes. It used to fail after
the load with the reader's error (`read failed`, or `[gzread] Is a directory`
under `--legacy-reader`). It now fails before the load with `fail to open file`
(`failed to open file` for the second input), exit status 1.

`-`, `<cmd` producers, URLs and the second input under `-p` are not checked.
With the default reader (not `--legacy-reader`, `--profile` or `--huge-pages`)
and only local files or stdin as inputs, the inputs are opened and the first
slice is read on a separate thread while the index loads; stdin may then be
read even if the load fails. On an x86-64 host that caps the load at 8 workers
(all but AMD Zen 3), and on any host when the index is staged in shared memory,
the thread opens the inputs during the load but reads once it is over
(`BWA_MEM3_PREREAD_HOLD=0|1` overrides; output the same either way). A
`<cmd` producer or a URL is still opened after the load.
Alignment output is unchanged. Details: [`mem` → Read inputs](../cli/mem.md#read-inputs).

## Changes catalog

| Item | bwa-mem3 PR | Upstream PR/issue | Status |
|------|-------------|-------------------|--------|
| `--meth` bisulfite alignment mode | [#13](https://github.com/fg-labs/bwa-mem3/pull/13) | — | fork-only |
| Vendored mimalloc allocator | [#19](https://github.com/fg-labs/bwa-mem3/pull/19) | — | fork-only |
| mimalloc purge delay off for `mem` | [#523](https://github.com/fg-labs/bwa-mem3/pull/523) | — | fork-only (on by default; `MIMALLOC_PURGE_DELAY` overrides; SAM byte-identical on a 5M-read-pair WGS slice, Graviton4, neon tier, and in the phix-derived CI regression, x86-64 Linux, avx2 build) |
| `--supp-rep-hard-cap` MAPQ rescoring | [#56](https://github.com/fg-labs/bwa-mem3/pull/56) | [bwa-mem2#260](https://github.com/bwa-mem2/bwa-mem2/issues/260) | fork-only (upstream issue open) |
| `--proper-pair-from-emitted` `FLAG` `0x2` source | [#363](https://github.com/fg-labs/bwa-mem3/pull/363) | — | fork-only (opt-in, off by default; default matches both upstreams) |
| `--md` MD tag form | [#754](https://github.com/fg-labs/bwa-mem3/pull/754) | — | fork-only (opt-in; the default `full` is unchanged output) |
| `--fastq-list` many FASTQs, a read group per row | [#1048](https://github.com/fg-labs/bwa-mem3/pull/1048) | — | fork-only (opt-in, off by default) |
| `--tie-break name` input-order-independent tie-breaks | [#767](https://github.com/fg-labs/bwa-mem3/pull/767) | — | fork-only (opt-in; the default `index` matches both upstreams, except on `-p` input that mixes pairs and single reads, [#1058](correctness.md#smartpe-template-ids)) |
| `--alt-project` ALT projection onto the primary assembly | [#775](https://github.com/fg-labs/bwa-mem3/pull/775) | — | fork-only (opt-in, off by default) |
| `--hic` Hi-C preset | [#372](https://github.com/fg-labs/bwa-mem3/pull/372) | — | fork-only spelling (opt-in, off by default; sets the same flag bits as `-5SP`, which both upstreams also accept, so identical by construction — the regression confirms byte-identity on phix-derived PE reads with `@PG` excluded, not a cross-host/cross-tier claim) |
| Structural index validation | [#832](https://github.com/fg-labs/bwa-mem3/pull/832) | — | fork-only (rejects inconsistent reference lengths and malformed sizes/tags in mem, shm staging and re-sa; not same-length content/provenance detection; valid bwa-mem2 indexes remain usable) |
| Ordinary `index` overwrite protection | [#832](https://github.com/fg-labs/bwa-mem3/pull/832) | — | fork-only (existing index artifacts require `--force`, unlike upstream `bwa index`; ordinary indexing builds in a staging directory and installs only a complete index, so a failed forced build keeps the old index usable ([#979](https://github.com/fg-labs/bwa-mem3/pull/979)), though the final moves are not atomic and `--meth` replacement is not transactional; on-disk format and bwa-mem2 index compatibility unchanged) |
| Contigs longer than `INT32_MAX` bases refused at index time | [#1001](https://github.com/fg-labs/bwa-mem3/pull/1001) | — | fork-only (upstream packs such a contig with a negative `.ann` length, and wrong offsets for the contigs after it, and exits 0; plain, `--meth` and `--meth-only` indexing refuse it before any existing output is touched, provided the FASTA does not change during the build (`--meth` rereads it after removing the old artifacts); a FASTA whose read ends in a parser-reported error or a truncated or corrupt gzip stream, which upstream packs up to that point and exits 0, is refused too (a lone `>` at the very end still reads as end of file, as upstream); every other FASTA indexes byte-identically by construction) |
| Repeated or empty contigs refused at index time, and an inconsistent contig table at load | [#1000](https://github.com/fg-labs/bwa-mem3/pull/1000) | — | fork-only (upstream indexes and aligns to such a FASTA with exit 0, and writes two `@SQ` lines with one `SN`, or one with `LN:0`, which samtools refuses; `index` now refuses it before any existing output is touched, with the same proviso as the row above. Every load, from disk or shared memory, refuses an index with a repeated name, contigs that do not tile the reference, or ambiguous-base runs that lie outside it, overlap or are out of order, so an existing index with a repeated name, or with a contig longer than `INT32_MAX` bases (stored with a negative length), must be rebuilt; one with an empty contig still loads. Every other FASTA indexes byte-identically, and every other index loads and aligns as before, by construction) |
| `bwa-mem3 convert-index` index from an existing `bwa index` | [#1049](https://github.com/fg-labs/bwa-mem3/pull/1049) | — | fork-only (a new command; the file is byte-identical to the one `bwa-mem3 index` writes at the same `-u` over the same `.pac`, by construction; see [convert-index](../cli/convert-index.md)) |
| `bwa-mem3 shm` shared-memory index | [#65](https://github.com/fg-labs/bwa-mem3/pull/65) | — | fork-only |
| `shm --meth` symmetry | [#67](https://github.com/fg-labs/bwa-mem3/pull/67) | — | fork-only |
| `shm --huge-pages` staged index on 1 GB pages | [#814](https://github.com/fg-labs/bwa-mem3/pull/814) | — | fork-only (Linux, opt-in; refused on AMD x86; alignment records byte-identical by construction; hg38 WGS (5M pairs), `-t 16`, clang 19, against shm on 2 MB pages: −1.7 % wall on Sapphire Rapids (AVX-512BW), −0.7 % on Graviton4 (NEON), no gain on Zen 4 (AVX-512BW)) |
| `HN:i` hit count tag | [#42](https://github.com/fg-labs/bwa-mem3/pull/42) | [lh3/bwa#438](https://github.com/lh3/bwa/pull/438) | fork-only (analogous to bwa aln) |
| `--bam=LEVEL` direct BAM output | [#12](https://github.com/fg-labs/bwa-mem3/pull/12) | — | fork-only |
| `--smem-dedup` SMEM deduplication | [#187](https://github.com/fg-labs/bwa-mem3/pull/187) | — | fork-only (opt-in, not byte-identical) |
| `--dedup` extension-DP job deduplication | [#415](https://github.com/fg-labs/bwa-mem3/pull/415) | — | fork-only (on by default via `auto`; alignment records byte-identical in every mode; headers excluded) |
| `--dedup-reads` whole-read-pair memoization | [#433](https://github.com/fg-labs/bwa-mem3/pull/433) | — | fork-only (on by default via `auto`; alignment records byte-identical in every mode; collapses duplicate read-pairs within a `-K` chunk) |
| `--ks-dedup` cross-read SA-interval deduplication | [#511](https://github.com/fg-labs/bwa-mem3/pull/511) | — | fork-only (on by default via `auto`; alignment records byte-identical in every mode; resolves each distinct `(k,s)` suffix-array interval once per SA-resolve chunk) |
| `--min-ext-len` short-seed extension filter | _pending_ | — | fork-only (opt-in, off by default) |
| `--rescue-skip[=true\|false]` drop hopeless mate rescues | [#349](https://github.com/fg-labs/bwa-mem3/pull/349), [#472](https://github.com/fg-labs/bwa-mem3/pull/472) | — | fork-only (opt-in, off by default; not byte-identical when enabled; `=false` opt-out requires no `--rescue-kmer`) |
| `--max-rescue-window INT` skip mate rescue over long windows | [#892](https://github.com/fg-labs/bwa-mem3/pull/892) | — | fork-only (opt-in, off by default (`0`); can change output with a nonzero cap: a rescue whose window, insert-size range plus mate length, is longer than `INT` is skipped; any nonzero cap is refused under `--compat` unless `--compat-allow-divergent`) |
| `bwa-mem3 pestat` + `mem --insert-size-file` insert-size distribution estimated once from a read-name-hash sample | [#970](https://github.com/fg-labs/bwa-mem3/pull/970) | — | fork-only (opt-in, off by default; without `--insert-size-file` the output is unchanged; with it every batch uses the file's distribution, so the proper-pair bounds, pairing and mate-rescue windows do not depend on `-K`, `-t` or input order, while equal-score ties still follow input order unless `--tie-break name`; `pestat --meth` estimates for `mem --meth`; under `--compat` a file with only FR estimated, with a positive std, is allowed, like `-I`, when `-I` accepts its mean and std, and one with FF, RF or RR estimated, with FR std 0, or with an FR mean and std `-I` refuses, is refused unless `--compat-allow-divergent`, since the upstreams' `-I` sets FR alone and they divide by its std) |
| `--seed-order` seed reordering | [#186](https://github.com/fg-labs/bwa-mem3/pull/186) | — | fork-only (opt-in, off by default) |
| Contained-seed extension skip (`--keep-contained-ext` opts out) | [#192](https://github.com/fg-labs/bwa-mem3/pull/192), [#850](https://github.com/fg-labs/bwa-mem3/pull/850) | — | fork-only (**on by default**, `--compat` included; byte-identical to the reference extension path by design, for any read length, `--meth` included: the default staged extension by construction, and the two-wave deferral it replaced (`BWA3_EXT_STAGED=0`) by a proof whose envelope the extension driver enforces; measured identical only on the workloads, hosts, architectures and SIMD tiers listed under [`--keep-contained-ext`](../cli/mem.md#--keep-contained-ext--opt-out-of-the-contained-seed-extension-skip); `--keep-contained-ext` runs the reference path; `--skip-contained-ext` is deprecated and accepted as a no-op) |
| `--max-extend-chains` chain-extension cap | [#193](https://github.com/fg-labs/bwa-mem3/pull/193) | — | fork-only (opt-in, not byte-identical) |
| `--extend-mate-concordant` mate-concordant chain retention | [#195](https://github.com/fg-labs/bwa-mem3/pull/195) | — | fork-only (opt-in, not byte-identical) |
| `--extend-tie-frac` / `--extend-tie-floor` score-gated chain-extension cap | [#269](https://github.com/fg-labs/bwa-mem3/pull/269) | — | fork-only (**default on under `--fast`** — including `--meth --fast` — at `0.95` / `1`; opt-in and off elsewhere, not byte-identical — the gate can drop candidate chains before banded-SW, moving secondaries / `XS` / `MAPQ`) |
| `--extend-csub` pruned-competitor `MAPQ` seed | [#269](https://github.com/fg-labs/bwa-mem3/pull/269), [#1084](https://github.com/fg-labs/bwa-mem3/pull/1084) | — | fork-only (**forced on under `--fast`**, including `--meth --fast`; opt-in elsewhere, not byte-identical — changes emitted `MAPQ` and `XS`, and the `MAPQ` copies in `MQ`, `SA` and, under `--meth`, `YQ`, on both the scalar SE and batched paired-end paths when the cap/gate prunes; a pruned chain counts against every alignment of the read except those it is shown not to overlap by the mask level, `-X`) |
| `--huge-pages` 1 GB huge pages for the index | [#405](https://github.com/fg-labs/bwa-mem3/pull/405), [#716](https://github.com/fg-labs/bwa-mem3/pull/716) | — | fork-only (Linux, opt-in, off by default; alignment records byte-identical, `@PG` `CL:` excepted; hg38 WGS (5 M pairs), `-t 16`, warm page cache, x86-64 AVX-512BW and AVX2: ~0.7 % faster on Sapphire Rapids, within noise on two Zen 4 instances (one other measured 0.6-1.1 % slower); see [Measured effect](../user-guide/allocator.md#measured-effect)) |
| `--compact-occ` / `BWA3_COMPACT_OCC` compact occurrence checkpoints | [#830](https://github.com/fg-labs/bwa-mem3/pull/830), [#831](https://github.com/fg-labs/bwa-mem3/pull/831) | — | fork-only (opt-in, off by default; lossless-layout design contract: unchanged alignment records for the same reads, run settings and suffix-array sampling, `@PG` `CL:` excepted; `shm --compact-occ` stages the compact layout and `mem` attaches a staged index in the layout it holds; see [the contract and validation limits](#--compact-occ-compact-occurrence-checkpoints)) |
| `--low-memory` / `BWA3_LOW_MEMORY` text-sampled suffix array (`tsa16`, `index --low-memory`, `shm --low-memory`) | [#846](https://github.com/fg-labs/bwa-mem3/pull/846) | — | fork-only (opt-in, off by default; byte-identical alignment records design contract at the same suffix-array sampling, `@PG` `CL:` excepted; needs `<idxbase>.tsa16`, bound to the index; refused for an index where a base occurs 2^32 times or more, such as a human-scale `--meth` seed index; see [the contract and validation limits](#--low-memory-text-sampled-suffix-array)) |
| Shared-memory huge-page warning (stderr) | [#831](https://github.com/fg-labs/bwa-mem3/pull/831) | — | fork-only (Linux, stderr-only; one `[W::bwa_shm_stage]` or `[W::bwa_shm_attach]` line per process when a staged index is not on huge pages, naming the `/dev/shm` remount (or, under `shmem_enabled` `[force]`, freeing or compacting memory) and the restage; not printed at `-v 1` or lower, for a segment smaller than one huge page, when `shmem_enabled` is `[deny]`, or for a `--huge-pages` stage; exit status and alignment records unchanged) |
| Transparent huge page fallback warning (stderr) | [#587](https://github.com/fg-labs/bwa-mem3/pull/587) | — | fork-only (Linux, stderr-only; at most one two-line `[W::]` warning per run, suppressed at `-v 1`; alignment records byte-identical, `@PG` `CL:` excepted, on 5M-pair WGS and WES slices (hg38), default and both `--compat` targets, on AWS Graviton 4 (arm64, NEON tier) and AMD Zen 5 (x86-64, AVX-512BW tier); CI's phiX smoke test also compares the records at `-v 3` and `-v 4` on the Linux x86-64 AVX2 row) |
| Missing read inputs reported before the index load | [#645](https://github.com/fg-labs/bwa-mem3/pull/645) | — | fork-only (confirmed missing paths, `ENOENT`/`ENOTDIR`, retain their message and exit status but fail before the load; other metadata errors defer to open/read after the load; a directory input now gets `fail to open file` before the load instead of the reader's error after it; stdin, producers, URLs and the second input under `-p` remain exempt; alignment output unchanged) |
| `mem -o` refuses to overwrite an input file | [#930](https://github.com/fg-labs/bwa-mem3/pull/930) | — | fork-only (an `-o` path that is an existing regular file and is the reference FASTA or a read file named on the command line, by device and inode so symlinks and hard links count, exits 1 before the index load and writes nothing; upstream truncates it; index components, the `-H` file, stdin, producers, URLs, non-regular files such as `/dev/null`, and `-o -` (stdout in every output format) are not checked; alignment output unchanged) |
| `mem -o -` writes SAM to stdout | [#1010](https://github.com/fg-labs/bwa-mem3/pull/1010) | — | fork-only (departure from upstream: bwa 0.7.19 and bwa-mem2 create a file named `-` for SAM output; bwa-mem3 writes to stdout in every output format, as `--bam` and `--meth` already did through htslib, `--compat` included, since this changes where the output goes, not its content; `-o ./-` still writes a file named `-`; alignment output unchanged) |
| `mem -H` with a path that cannot be opened is an error | [#1015](https://github.com/fg-labs/bwa-mem3/pull/1015) | — | fork-only (an `-H` value not starting with `@` that `fopen` cannot open, an empty path included, or that names a directory, prints `[E::main_mem] -H <path>: cannot open: <reason>` and exits 1 before the index load, `--compat` and `--compat-allow-divergent` included; bwa 0.7.19 and bwa-mem2 v2.2.1 (by inspection of its source, not run) skip it without a message, exit 0 and leave its header lines out; a file that opens but fails to read still exits 1 with `error reading -H header stream` ([#464](https://github.com/fg-labs/bwa-mem3/pull/464)) where both targets exit 0 (by inspection of their source), and a last line without a newline is still accepted where both targets abort (bwa 0.7.19 run, bwa-mem2 by inspection of its source); output unchanged for a file that opens and reads cleanly; see [`mem` → `-H`](../cli/mem.md#-h-strfile--extra-header-lines)) |
| Paired files with different read counts are an error | [#983](https://github.com/fg-labs/bwa-mem3/pull/983) (first proposed in [#931](https://github.com/fg-labs/bwa-mem3/pull/931)) | — | fork-only (all targets including both `--compat` targets; exits 1 where bwa and bwa-mem2 warn and exit 0 with the pairs read so far; equal read counts that read without error, single-end and `-p` unchanged; see [Equivalence](equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture)) |
| SAM, BAM and CRAM read input is an error | [#1059](https://github.com/fg-labs/bwa-mem3/pull/1059) | — | fork-only (all targets including both `--compat` targets; exits 1 and names the file, where it was read as junk records with exit status 0; FASTQ and FASTA input unchanged; see [`mem` → Read inputs](../cli/mem.md#read-inputs)) |
| Certified adaptive extension band (`--no-band-cert` to disable) | [#420](https://github.com/fg-labs/bwa-mem3/pull/420) | — | fork-only (**default on**, alignment records byte-identical by a per-pair certificate — `@PG` `CL:` excepted; throughput measured on a 5M-read WGS slice, Apple M2 Max / arm64 NEON tier — see [the measurement](#certified-adaptive-extension-band-default-on---no-band-cert-to-disable) for full scope) |
| First input slice read while the index loads (`BWA_MEM3_PREREAD_HOLD`) | [#864](https://github.com/fg-labs/bwa-mem3/pull/864) | — | fork-only (default reader with only local-file or stdin inputs; not under `--legacy-reader`, `--profile` or `--huge-pages`, and a `<cmd` producer or URL is still opened after the load; on an x86-64 host that caps the load at 8 workers (all but AMD Zen 3), and on any host when the index is staged in shared memory, the inputs are opened during the load and the slice is read once it is over, `BWA_MEM3_PREREAD_HOLD=0\|1` overrides; hg38 plain FASTQ, 50k / 200k / 1M pairs, `-t 16`, clang 19: with the other input-path changes made with it, wall time 15–26 ms lower on Sapphire Rapids and 11–50 ms lower on Zen 4 (x86-64, AVX-512BW tier), and against reading during the load (`BWA_MEM3_PREREAD_HOLD=0`) the hold alone saved 35–53 ms and 27–48 ms, see [the measurement](performance.md#first-input-slice-read-after-the-index-load-on-x86-64); the slice's input errors are held back and printed where they were before; alignment output unchanged; see [`mem` → Read inputs](../cli/mem.md#read-inputs)) |
| One batch of read-ahead for paired-end input (`BWA_MEM3_READ_AHEAD`) | [#864](https://github.com/fg-labs/bwa-mem3/pull/864) | — | fork-only (on by default; single-end input keeps two batches; output unchanged; hg38 5M paired-end at `-t 16`, clang 19: peak RSS 0.14 GB lower on Graviton 4 (arm64, NEON tier) and 0.20 GB lower on Zen 4 (x86-64, AVX-512BW tier), CPU and wall time unchanged within noise; see [the measurement](performance.md#one-batch-of-read-ahead-for-paired-end-input)) |
| Reads held two bits a base (`BWA3_READS_2BIT`) | [#864](https://github.com/fg-labs/bwa-mem3/pull/864) | — | fork-only (off by default, `BWA3_READS_2BIT=1` turns it on; output byte-identical by construction; hg38 5M paired-end and single-end at `-t 16` and chr21 at `-t 8`, clang 19: peak RSS 0.04–0.21 GB lower on every host; CPU time 0.1–1.2% higher on Zen 3 (x86-64, AVX2 tier), Zen 4 (AVX-512BW tier and forced AVX2) and Sapphire Rapids (AVX-512BW tier); on Graviton 4 (arm64, NEON tier) a later A/B (hg38 5M paired-end and single-end and 1M paired-end, `-t 16`, 6 interleaved runs, clang 19.1.7) measured 0.1–0.2% more CPU for 0.3–0.7% lower peak RSS; see [the measurement](performance.md#reads-held-two-bits-a-base)) |
| BGZF input decoded on several threads (`BWA_MEM3_BGZF_THREADS`) | [#864](https://github.com/fg-labs/bwa-mem3/pull/864) | — | fork-only (on by default above `-t 16` only; `-1` keeps decoding serial even with an explicit worker setting; plain text is unaffected and plain gzip decodes serially, though an extra field longer than the 18-byte sniff can temporarily start workers until the full header reveals no `BC` subfield or a malformed extra field; output byte-identical; hg38 5M reads as BGZF on a 96-core Graviton 4 (arm64, NEON tier), clang 19: wall time 14.4% lower single-end and 2.8% lower paired-end at `-t 64`, 25.7% and 5.5% at `-t 96`, peak RSS 0.1–0.37 GB higher; at `-t 16` unchanged on Graviton 4, Zen 4 and Sapphire Rapids (x86-64, AVX-512BW tier); see [the measurement](performance.md#bgzf-input-decoded-on-several-threads)) |

---

**See also:**
[Methylation Reference → Overview](../methylation/overview.md) ·
[User Guide → Memory allocator](../user-guide/allocator.md) ·
[User Guide → Output: SAM/BAM, headers, tags](../user-guide/output.md) ·
[Getting Started → Quick start: shared-memory index](../getting-started/quick-shm.md) ·
[Best Practices → Output format](../best-practices/output-format.md)
