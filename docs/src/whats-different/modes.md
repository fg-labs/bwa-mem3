# Alignment modes: plain, `--compat`, and `--fast`

bwa-mem3 can be run three ways, and they differ in **what alignments come out** — not just
in speed. This page is the short, side-by-side statement of that difference; each row links to
the page with the full evidence.

Two things vary between the modes: the **alignment records** (where each read maps, and its
score/`MAPQ`/`FLAG`/`CIGAR`) and the **wrapper** (the additive AUX tags and the header block).
Keeping those two straight is the whole point of this page.

| mode | where reads align (records) | AUX tags | header |
|---|---|---|---|
| **plain** (default) | bwa-mem3's best judgment: bwa-mem2's alignments **plus bonafide correctness fixes** | adds `MQ:i`, `HN:i` | default `@HD`, `@PG:bwa-mem3`, `@SQ` enriched from a `.hdr`/`.dict` sidecar |
| **`--compat=bwa-mem2`** | reproduces **bwa-mem2 v2.2.1**'s alignment records | `MQ`/`HN` suppressed | matches bwa-mem2 v2.2.1 except `@PG` (still `bwa-mem3`) |
| **`--compat=bwa-mem`** | reproduces **bwa 0.7.19**'s alignment records — *including its divergences from bwa-mem2* | `HN` suppressed, `MQ` kept | matches bwa 0.7.19 except `@PG` (still `bwa-mem3`) |
| **`--fast`** | perf-driven — reshuffles the low-confidence tail (details below) | bwa-mem3 tags | bwa-mem3 header |

`--compat` rejects any bwa-mem3-only lever that can change alignments or MAPQ, since the upstream has
no such knob to reproduce its behavior. `--fast` and `--meth` are **always**
refused — category errors, not divergences: `--fast` is an opaque multi-flag bundle, and no target
has a bisulfite mode. The rest — `--smem-dedup`, `--adaptive-band`, `--max-extend-chains`,
`--min-ext-len`, `--extend-tie-frac`, `--rescue-kmer`, `--max-rescue-window`, `--supp-rep-hard-cap`, `--seed-order`,
`--chunk-cap`, `--proper-pair-from-emitted`, `--tie-break name` and `--alt-project` — are a hard error too, as is
the output-only `--md none` (both targets always write `MD`) and, under `--compat=bwa-mem2` only,
`-u` and a `-z` other than 0.80 (bwa added both options in 0.7.18, after bwa-mem2 forked;
[#690](https://github.com/fg-labs/bwa-mem3/pull/690), [#1007](https://github.com/fg-labs/bwa-mem3/pull/1007)), but they
can be forced with **`--compat-allow-divergent`**, which keeps the target's output *conventions*
with a lever engaged (byte-identity is then no longer guaranteed). Other shared knobs the upstream also has
(scoring, seeding widths, `-T`, …) are **not** guarded — changing one moves both sides to the same
operating point. There are exceptions. One at ordinary gap costs is an insertion gap open of 0
(`-O x,0` or `-O 0`): bwa's mate rescue (and bwa-mem2's below AVX-512BW) under-scores some
insertions there and bwa-mem3's does not, so output differs. Gap costs large enough to wrap the
alignment kernels' lanes can differ too, as can mate rescue at an effective `-B 128`, where bwa's
8-bit rescue stops early (see
[Equivalence → Where `--compat` output differs from its target](equivalence.md#compat-exceptions)).

## 1. Plain (default) — a drop-in that fixes real bugs

With no flags, bwa-mem3 emits its own best output: bwa-mem2's alignments plus a set of
**bonafide correctness fixes** (SIMD scoring convergence, deterministic tie resolution, crash and
undefined-behavior fixes, and the two records where bwa-mem2's port diverges from bwa —
[#310](https://github.com/fg-labs/bwa-mem3/issues/310) and
[#469](https://github.com/fg-labs/bwa-mem3/pull/469)), plus two additive tags (`MQ:i`, `HN:i`) and an enriched header. The
differences from bwa/bwa-mem2 are believed to be genuine *improvements*, and they are small. On
the cells re-measured after the release-0.7.1 parity restoration, the plain profile is
**byte-concordant with bwa-mem2 v2.2.1** on the alignment records — differing only by the two
additive tags and the header. Strip those and the records are identical. Scoped to what was
measured: the complete alignment-record stream (`MQ:i`/`HN:i` stripped) is byte-identical on
`wgs-5M`, `wes-5M`, and `hic-1M` — 22.5 M records including 436 k supplementary — measured on
x86 `c6a` (AVX2), with a `c6a`/`c8g` cross-architecture check confirming the Arm `c8g` (NEON)
build is byte-identical to it. Separately — a **primary-alignment-only,
x86-only** spot check that the `c6a`/`c8g` cross-architecture check above does **not** cover —
**zero** primary alignments diverge (same `POS`/`CIGAR`/`FLAG`/`MAPQ`) on a 1,066,668-record
HG00096 WGS slice (hg38); supplementary and secondary records on that slice were not compared.
The genome-wide, multi-sample re-run that would extend this past those named cells is still pending.

This is the mode to run for a new pipeline, and the mode to validate first when migrating. See
[Equivalence with bwa-mem2](equivalence.md) for the field-by-field audit and the exact datasets
each claim is scoped to, and [Coming from bwa or bwa-mem2](../getting-started/migrating.md) for
the migration sequence.

## 2. `--compat=<target>` — reproduce a specific upstream exactly

`--compat` shapes bwa-mem3's output to be byte-for-byte identical to a **specific** upstream
release on the **alignment records**: `--compat=bwa-mem2` for bwa-mem2 v2.2.1, or `--compat=bwa-mem`
for bwa 0.7.19. Use it to validate a bwa-mem3 rollout against an existing bwa/bwa-mem2 golden with a
plain `diff` — excluding the `@PG` line, which still names `bwa-mem3` and is unmatchable by
construction, and passing matching `-t` (or a pinned `-K`) on both sides so batch boundaries line up.
The exceptions listed above still apply: at an insertion gap open of 0 (`-O x,0` or `-O 0`), at
gap costs that wrap the kernel lanes, and for mate rescue at an effective `-B 128`, the records can
differ from the target's (see
[Equivalence → Where `--compat` output differs from its target](equivalence.md#compat-exceptions)).
At a pinned `-K`, bwa-mem3's own records do not depend on `-t` (see
[Equivalence → Batch size, `-t`, and why comparisons need `-K`](equivalence.md#batch-size--t-and-why-comparisons-need--k)).
Correctness fixes marked "also under `--compat`" in the [changes catalog](correctness.md#changes-catalog)
apply here too; one concerns ordinary input, interleaved `-p` input with both pairs and unpaired
reads ([details](correctness.md#-p-split-a-pair-at-a-batch-boundary-after-an-unpaired-read-pr-971)).

Three things to know:

- **The two targets are not interchangeable.** bwa and bwa-mem2 diverged from each other on the
  very fields `--compat` shapes (bwa gained a default `@HD` and the `MQ:i` tag after bwa-mem2
  forked), so matching one means *not* matching the other. Pick the target for the aligner you
  actually validate against.
- **Each `--compat` target reproduces its upstream's alignments where the two upstreams
  disagree.** `--compat` is almost entirely output-shaping (tags and header), but on the two known
  records where bwa-mem2's port is not faithful to bwa, `--compat=bwa-mem` follows bwa and
  `--compat=bwa-mem2` follows bwa-mem2, while plain bwa-mem3 takes bwa's answer, the fix. First,
  the "all candidate chains were weight-filtered" path, where bwa leaves the read **unmapped** and
  bwa-mem2 aligns it from the rejected chain ([#310](https://github.com/fg-labs/bwa-mem3/issues/310),
  default fixed in [#489](https://github.com/fg-labs/bwa-mem3/pull/489)); unreachable at default
  settings — it needs `-W` or an `-x pacbio`/`pbref`/`ont2d` preset. Second, the suffix-array
  sentinel offset ([#469](https://github.com/fg-labs/bwa-mem3/pull/469)): bwa-mem2 v2.2.1's
  pipelined SA lookup places a hit in the first few bases of the concatenated reference a few
  bases too far left; latent on hg38 but reachable on small or custom references. This is why some or all
  alignments *can* differ between the two compat targets, and between
  `--compat=bwa-mem2` and plain — depending on `-W` and the input — beyond tags and header.
  Plain also differs from both targets, which agree with each other here, on `-p` input that
  mixes pairs and unpaired reads: the targets keep the upstreams' tie-breaks and plain
  [does not](correctness.md#smartpe-template-ids).
- **Some bug fixes apply under `--compat` too.** The
  [divergence list](equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture) marks
  each one "all targets including both `--compat` targets"; on the input a fix reaches, neither
  target matches its upstream. One is the `.alt` reader: a `.alt` file of bare names whose last
  line has no final newline now flags that last name ALT, where both upstreams drop it
  ([#1009](https://github.com/fg-labs/bwa-mem3/pull/1009)). A whole SAM-format `.alt`, such as
  GRCh38's, is read as before; one cut off inside its first QNAME is read as bare names (see
  [Equivalence → Methylation ALT projection](equivalence.md#methylation-alt-projection)).

See [`mem` → `--compat`](../cli/mem.md#--compattarget--byte-identical-output-for-another-aligner)
for the per-target field table and
[Equivalence → Byte-identical output](equivalence.md#byte-identical-output---compat) for the
validation totals.

## 3. `--fast` — faster, at the cost of the low-confidence tail

`--fast` turns on a bundle of characterized speed levers (see
[`mem` → `--fast`](../cli/mem.md#--fast--speed-preset-opt-in-not-byte-identical) and
[Settings profiles](../best-practices/settings-profiles.md)). Unlike the fixes in plain mode,
these levers **change alignments to gain speed**, so `--fast` output is *not* diff-compatible
with the default. It is worth understanding along **two separate axes**:

- **Accuracy (does it map reads correctly?) — neutral.** Against simulated golden truth,
  `--fast` places reads correctly at the same rate as the default: the placement-correct rate
  moves by **≤0.02 pp** across the WGS and methylation sims, with no change in the unmapped rate
  (release-validation matrix, measured with the earlier K-mer-band `--fast`; see below).
  On the bisulfite sims both placement and per-CpG methylation correlation are unchanged from the
  default (a free ~1.5–2× speedup). It does not map fewer reads, or map them to worse places on
  average.
- **Record concordance (does it produce the same records as the default?) — no.** `--fast`
  re-places a real fraction of records — roughly **3% of positions on WGS, up to ~6% on a
  high-depth amplicon panel** (same matrix and preset) — and moves `MAPQ`, `XS`, and secondary
  alignments on more.

`--fast` keeps the default's mate-rescue method, exact rescue pruning; of its levers only `-m 10`
changes the rescue procedure itself, by capping the rescue rounds (its batch cap can still move
rescue windows, through the per-batch insert-size estimate). Earlier releases also banded rescue to
a K-mer anchor (`--rescue-kmer=6`), and the matrix figures on this page were measured with that band.
`--fast` still does under `--meth-context cpg`, where rescue can neither prune nor use the `--meth`
band and the full-window SW costs Graviton4 (NEON) ~10 % CPU; see
[`--fast`](../cli/mem.md#--fast--speed-preset-opt-in-not-byte-identical) for the measurements.

The matrix `--fast` figures on this page come from one auditable scope: the
[benchmark](../performance/benchmarks.md) release-validation matrix — five real
cells (`wgs-5M` for WGS, `panel-twist-5M` for the high-depth amplicon panel, and `wes-5M` at
5 M reads each, plus `hic-1M` and `sbx-1M` at 1 M reads), run across every SIMD tier bwa-mem3
ships (AVX2 `c6a`, AVX-512 `c7a`/`c7i`,
NEON `c7g`/`c8g`; methylation on `m7i`), each a `.4xlarge` (16-vCPU) host at `-t 16` with the
per-batch size pinned to `-K 160000000` (160 M bases, the historical `chunk_size × 16` default)
on both bwa-mem3 and the bwa-mem2 baseline, on hg38, with placement accuracy graded against
simulated golden truth. That page carries the per-cell, per-architecture breakdown. Outside that
scope, dropping the K-mer band ([#1029](https://github.com/fg-labs/bwa-mem3/issues/1029)) moved
`--fast` records toward the default's, identically on every tier measured; the hosts, workloads
and figures are in [`mem` → `--fast`](../cli/mem.md#--fast--speed-preset-opt-in-not-byte-identical).

Those two facts are reconciled by *which* reads move: **`--fast` reshuffles the low-confidence
tail and almost nothing else.** Binning the reads it re-places by the confidence (`MAPQ`) of the
default alignment, on the `wgs-5M` and `panel-twist-5M` cells above:

- **~85%** of all moved reads had `MAPQ 0` in the default run, and **~92%** had `MAPQ < 10`;
- the confident **`MAPQ`-60 core barely moves — ≤0.45%** of those reads on the amplicon panel,
  and just **0.011%** on WGS.

The reads that move are near-ties among repetitive or ambiguous loci, where which copy wins is a
coin-flip that does not affect truth-recall — which is exactly why accuracy stays neutral. The
larger record-divergence on amplicon data is not `--fast` being more aggressive there; it is that
such data is dominated by `MAPQ`-0 reads to begin with, so there is simply more low-confidence
material to shuffle.

**When to use it.** `--fast` is a good opt-in choice for a new high-throughput pipeline where you care
about the confident, uniquely-mapped calls. Evaluate it critically for your application if you
depend on **exact record identity** (e.g. re-validating against a default-mode golden),
**`MAPQ` calibration in repetitive regions**, or **which repeat copy is reported** (some
depth-, CNV-, or repeat-aware analyses).

**Split reads.** `--fast` reports fewer supplementary alignments than the default mode, because it
drops weaker candidate chains before extending them. If your analysis depends on split reads, such
as calling translocations, compare it with the default mode on your own data first.

## Which mode should I use?

- **Migrating an existing bwa/bwa-mem2 pipeline, or validating against one** → **plain**, and
  add `--compat=<your reference aligner>` if you want a byte-clean `diff` of the alignment records
  (exclude `@PG`, and match `-t` or pin `-K` on both sides). With an insertion gap open of 0
  (`-O x,0`), wrapping gap costs or an effective `-B 128`, expect the differences listed under
  [Where `--compat` output differs from its target](equivalence.md#compat-exceptions).
- **A new pipeline** → **plain** (safe drop-in) or **`--fast`** (faster; most confident calls
  are preserved, but a small `MAPQ`-60 fraction can move, and the low-confidence tail is
  reshuffled).
- **Reproducing a specific bwa or bwa-mem2 release exactly** → **`--compat`** with the matching
  target.

---

**See also:**
[Overview](overview.md) ·
[Equivalence with bwa-mem2](equivalence.md) ·
[Coming from bwa or bwa-mem2](../getting-started/migrating.md) ·
[Settings profiles: drop-in vs recommended](../best-practices/settings-profiles.md) ·
[CLI Reference — `mem`](../cli/mem.md)
