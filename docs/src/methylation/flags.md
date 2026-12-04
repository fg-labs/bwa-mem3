# Flags: --meth chemistry, --meth-context, --meth-scoring, --meth-mapq, --meth-mapq-max-len, --meth-tags, --set-as-failed, --chimera-qc, --meth-cert-budget

`--meth` itself takes an optional chemistry argument. Alongside it,
`--meth-context` selects where a conversion is free,
`--meth-scoring` selects the scoring model, `--meth-mapq` how MAPQ is computed (and `--meth-mapq-max-len` for
which read lengths) and `--meth-tags` selects which
Bismark tags are emitted; `--set-as-failed` and `--chimera-qc`
control QC behavior during BAM post-processing (both affect the chimera QC and
strand-filtering logic inside `meth_mem_aln_to_bam`, `src/meth_bam.cpp`).

## `--meth[={emseq|taps|5base}]`

All chemistries require [directional libraries](overview.md#library-orientation).

Selects the **methylation chemistry**. Defaults to `emseq`, so a bare `--meth`
keeps the EM-seq chemistry it always had. Its scoring default is now `genomic`
rather than `collapsed`, so scores, `MAPQ`, `NM` and placements can change on
upgrade; pass `--meth-scoring collapsed` for the previous scoring. When `--meth` is given more than once, the last
one wins: `--meth=taps --meth` is EM-seq, and `--meth --meth=taps` is TAPS.

| Value | Chemistry | Which cytosines convert to T |
|-------|-----------|------------------------------|
| `emseq` (default) | bisulfite / EM-seq | **un**methylated C (aliases: `em-seq`, `bisulfite`) |
| `taps` | TET-assisted pyridine borane | **methylated** 5mC/5hmC |
| `5base` | Illumina 5-base | **methylated** 5mC (alias: `5-base`) |

`5base` has the same alignment, `XM:Z` polarity and `neutral` default as
`taps`; see [Illumina 5-base libraries](5base.md) for why, for its
measurements, and for the 5hmC difference.

> **Use `--meth=taps`, not `--meth taps`.** The argument is optional, and
> `getopt_long` only accepts optional arguments in the `=` form; a separate word
> is parsed as a positional (i.e. your first FASTQ).

**What the chemistry changes — and what it does not.** Every chemistry produces
the *same* base change as far as the aligner can see (ref C → read T on the top
strand, ref G → read A on the bottom). Seeding, the converted index, and the
scoring matrices are therefore **shared**, which is why TAPS reads align correctly
even without this flag. The chemistries differ only in *which* cytosines convert,
and that inverts the meaning of the observed base when **calling** methylation:

| Read base at a reference C | `emseq` | `taps` |
|---|---|---|
| `C` (retained) | methylated (`Z`) | **un**methylated (`z`) |
| `T` (converted) | **un**methylated (`z`) | methylated (`Z`) |

So the flag changes the `XM:Z` call polarity and, unless `--meth-scoring` is
given, the scoring default (`neutral` for `taps`/`5base`, `genomic` for `emseq`),
which can change alignment scores and placements. CpG/CHG/CHH
context classification is a property of the reference, not the chemistry, and is
identical either way.

> **Using `--meth` on TAPS data inverts every methylation call.** Measured on
> 4.07 M simulated TAPS reads against full hg38, aligner `XM:Z` correlated
> **r = −0.956** with truth over ~600 k CpG sites; with `--meth=taps` the same
> reads give **r = +0.956** (RMSE 0.777 → 0.117). Percent methylation comes out
> as `1 − truth`, silently. Always pass `=taps` for TAPS libraries, or suppress
> `XM:Z` and call with a TAPS-aware extractor such as Rastair.

**Scoring default.** `--meth=taps` and `--meth=5base` default `--meth-scoring` to `neutral`
(bare `--meth` defaults to `genomic`). TAPS converts only the methylated
cytosines, so conversions are far sparser than under EM-seq — 3.2 % of cytosines
versus 94.6 % on a matched chr22 simulation — and the collapsed 3-letter alphabet
costs specificity it no longer buys back. `neutral` goes one step past `genomic`:
it scores the conversion cell as `0` rather than a full match, so a sparse TAPS
conversion is *tolerated* without *rewarding* spurious C→T alignments. Measured on
4.07 M simulated TAPS reads against full hg38, across three methylation loads:
`neutral` placed 95.95–96.01 % (essentially the 96.02 % unconverted ceiling),
`genomic` 95.68–95.73 %, `collapsed` 95.37–95.43 % — a robust +0.24–0.28 pp over
`genomic` — with **identical** MAPQ calibration (60+ bin 99.99 % either way) and
`NM` (mean 1.966 vs 1.969), so the gain is not bought with over-confidence or
inflated edit distance. An explicit `--meth-scoring` always wins.

## `--meth-scoring {collapsed|genomic|neutral}`

Selects how the 4-letter scoring matrix treats bisulfite/TAPS-converted bases.
`bwa-mem3 --meth` scores against the original reference, so it can collapse the
conversion (bwameth-style), keep it variant-aware, or merely tolerate it.

**Accepted values:**

- `collapsed` (opt-in) — free **both** conversion
  directions: C↔T *and* G↔A are interchangeable (a two-cell matrix). Reproduces
  bwameth's collapsed-space **placement** and sets the mismatch penalty to `-B 2`.
  Use this when you need bwameth-compatible read placement.
- `genomic` (**default for `--meth`/`--meth=emseq`**) — free **only** the conversion direction (a one-cell matrix), scored
  as a full match (`+A`), so the mirror cell stays a real mismatch. A genuine C/T
  or G/A variant on that mirror cell (ref `T` × read `C` on OT, ref `A` × read
  `G` on OB) is penalized and counts toward `NM`, making the BAM usable
  for variant calling; a variant in the conversion direction itself shares the
  freed cell with a conversion and is not counted in `NM` (under
  `--meth-context cpg`, only at a CpG; see below)
  ([why](overview.md#which-real-variants-stay-visible)). Keeps bwa's default `-B 4`.
- `neutral` (**default for `--meth=taps` and `--meth=5base`**) — free only the conversion direction,
  but score it `0` rather than `+A`: tolerated but not rewarded. Best for TAPS,
  whose conversions are sparse, where a full-match reward over-credits spurious
  C→T alignments (see the measurement above). Keeps `-B 4`; the mirror cell stays
  a mismatch, so real variants still count toward `NM` on the same terms as
  `genomic`.

> **Warning — do not use `neutral` with EM-seq / bisulfite**
>
> EM-seq converts most cytosines (~95 % vs ~3 % for TAPS), so scoring every
> conversion `0` takes several points off a short read at its true locus: it
> falls below `-T`, or loses to a locus elsewhere that matches it T for T. The
> reads lost first are the unmethylated, conversion-rich ones, so the methylation
> measured on the reads that remain is biased upward. `bwa-mem3` prints a warning
> for `--meth-scoring neutral` with `--meth`, `--meth=emseq` or
> `--meth=bisulfite`. For EM-seq use the default `genomic`, or `collapsed` for
> bwameth-compatible placement.
>
> Measured on simulated EM-seq single-end reads (15,000 per read length; CpG
> methylation from an island/shore/open-sea model, conversion 0.999, at most 1 %
> sequencing errors) against a 12 Mb hg38 slice (chr22:20–28 Mb and
> chr21:30–34 Mb) with `mem -k 14 -T 18` (an arm64 build; the scoring does not
> depend on the SIMD tier). Correct means the same contig and a start within
> 10 bp of the truth:
>
> | read length | `neutral` | `genomic` | `collapsed` |
> |---|---|---|---|
> | 20 bp | 19.8 % (70.3 % unmapped) | 73.4 % | 72.7 % |
> | 25 bp | 63.0 % (19.1 % unmapped) | 83.3 % | 83.0 % |
> | 36 bp | 88.7 % | 90.3 % | 90.0 % |
> | 76 bp | 96.5 % | 96.8 % | 96.6 % |
>
> Lowering `-T` does not fix it: at `-T 8` no 20 bp read is left unmapped, yet
> `neutral` places 60.4 % correctly vs 73.9 % for `genomic`, with six times as
> many wrong placements at MAPQ ≥ 20 (0.23 % vs 0.04 %). CpG methylation over
> the correctly placed 20 bp reads at MAPQ ≥ 20 is 0.86 under `neutral` at
> `-T 18` (0.91 at `-T 8`) vs 0.67 under `genomic`, against 0.52 in the
> simulated truth.

> **Important — `collapsed` is a placement drop-in, not byte-identical to bwameth**
>
> `collapsed` *closely tracks* bwameth's placement but scores against the original
> 4-letter reference, so ~1% of records differ from bwameth.py in `POS`/`CIGAR`/`MAPQ`.
> **If you are pinned to a specific bwameth release, re-validate against your own
> bwameth output** — see [bwameth.py drop-in mapping](bwameth-mapping.md) for the
> full caveat.

**Effect on output:**

The mode changes alignment score, `MAPQ`, `NM`, and occasionally placement
and CIGAR, and with them `MD`; for the same alignment, `MD` is identical in
every mode, because it is literal. On a real C/T (or G/A) variant under a seed,
`genomic` lowers the score by `-A + -B` (the match score plus the mismatch penalty) relative to
`collapsed` — the freed match becomes a mismatch — which can break paralog ties
in `genomic`'s favor and avoid spurious indels. `neutral` scores the conversion
at `0`, i.e. `-A` relative to `genomic`, so a converted base neither helps nor
hurts a seed the way a match or mismatch would; it is the strictest of the three.
The Bismark `XR`/`XG`/`XM` tags and the `SEQ` field are identical in all modes.

**When to use it:**

Keep `collapsed` for methylation-only workflows that must match bwameth placement
(e.g. clinical pipelines validated against a bwameth release). Choose `genomic`
when you want one BAM that serves both methylation *and* variant calling, or want
the aligner to distinguish real variants from conversions. Prefer `neutral` for
TAPS and 5-base (their default), where conversions are sparse and rewarding them as matches
costs placement specificity — it keeps variants visible for variant calling on the
same terms as `genomic` while placing sparse-conversion reads more accurately.
For TAPS that is +0.24–0.28 pp over `genomic` on the 4.07 M-read
simulated-TAPS-against-hg38 measurement described under
[`--meth[={emseq|taps|5base}]`](#--methemseqtaps5base); no equivalent
measurement exists for real TAPS libraries yet. For 5-base it is +0.19 pp on
simulated 5-base reads ([measurement](5base.md#measured-on-simulated-5-base-reads)).

> **Note — `-B` follows the mode, but you can override it**
>
> `collapsed` sets `-B 2`; `genomic` and `neutral` keep `-B 4` by default. An
> explicit `-B` overrides the mode default and still reaches the per-strand
> matrices, whether it appears before or after `--meth`. The other `--meth`
> defaults (`-L 10 -U 100 -T 40 -M -C`) are the same across modes.

## `--meth-mapq {conversion-blind|scoring}`

`mem` and `aln` both take it. This section describes the option and `mem`'s cap;
[`aln` computes its cap differently](#conversion-blind-mapq-in-aln).

Under `genomic` scoring the mirror cell (reference `T` × read `C` on OT, reference
`A` × read `G` on OB) is a mismatch. A short read that kept a methylated CpG `C`
is then unique where a fully converted copy of the same molecule is not, because
every competing locus with a `T` at that position costs a mismatch. Filtering on
MAPQ therefore selects methylated molecules, and CpG methylation from short reads
comes out too high.

**Accepted values:**

- `conversion-blind` (**default for `--meth`/`--meth=emseq` with `genomic` scoring**)
  — cap each record's MAPQ at an estimate of the MAPQ the same run gives with the
  mirror cell freed as a conversion, at the same penalties; a locus that wins with
  the mirror cell free gives a cap of 0. The estimate reprices the alignments this
  run found, keeping the gap placement of their genomic alignments: apart from the
  mate-rescue window (below), it does not search again for alignments or gap
  placements that only the mirror-free scoring would choose. Placement, CIGAR, `NM`,
  `MD`, `XA`, `SA`, the Bismark tags, pairing and mate rescue are unchanged, so the
  record is `genomic`'s in every field but MAPQ (and the MAPQ that `MQ:i` and `SA:Z`
  repeat). A record whose MAPQ the cap lowered carries the MAPQ it would otherwise
  have (the `scoring` one, after the supplementary rules and the `--chimera-qc`
  ceiling of 1) in `YQ:i`, whatever `--meth-tags` selects; a record whose uncapped
  MAPQ is no higher than its emitted one after that ceiling carries none. `AS:i` and
  `XS:i` stay `genomic`'s, so filter on MAPQ, not on those.
- `scoring` — MAPQ follows `--meth-scoring`, as before. The default (and the only
  value accepted) for `--meth=taps`, `--meth=5base` and `--meth-scoring neutral`:
  their reads are mostly unconverted, so freeing the mirror cell discards most of
  what places a short read. Under `collapsed`, which already frees the mirror cell,
  the two values are the same.

The CPU costs in this section and the next were measured on an AWS c8g.8xlarge (Graviton4, 32
vCPUs; Linux, arm64, NEON tier; clang 19), `-t 32`. The accuracy numbers were measured on an
Apple M2 Max (arm64, NEON tier) and reproduced exactly on that host.

**Computation without ALT projection.** After a read's alignments are selected, they are copied and
each one is rescored with the mirror cell free: it gains `A+B` for each mirror
mismatch on the path its score was taken from (its diagonal when it is certainly
gap-free, else its alignment, made with the same band as the emitted CIGAR), and it may then
extend past where the genomic extension stopped, within the read and its contig; a copy that
gains takes the span of that path. The same primary
selection and MAPQ then run on the copies. For a pair, the copies go through the same pairing (with the batch's
insert-size estimate); an end that pairing places where the real one does is capped
at the MAPQ it gives that end, any other end at 0. Otherwise (a single read, an end the
copies leave unpaired, or an ALT record) an alignment is capped at the MAPQ the copies
would write for it: when they emit it as a supplementary record behind a different first
record, that record's MAPQ lowers it, as in ordinary output (not under `-q`, `-5` or
`--hic`, nor for an ALT record), and a supplementary record (or, when the copies
pair, an ALT record) whose chain is repetitive past `--supp-rep-hard-cap` gives 0.
A single read rescores its primaries and only
the other alignments a mirror-free gain could bring within reach of a primary; a pair rescores every alignment that can
gain, since the pairing MAPQ counts near-ties of the second-best pair, which can lie far below
the chosen one. A mate found by mate rescue also takes its rescue window's second-best alignment
as a competitor (`csub`); the shadow aligns that window again with the mirror cell free, when
the mate has a base the mirror cell can free, and keeps the higher second-best. With
[`--rescue-kmer`](../cli/mem.md#--rescue-kmerk----rescue-band-int--banded-mate-rescue-opt-in-not-byte-identical),
the rescue SW runs on the window's K-mer band when the anchor scan finds one (else on the whole
window), and the shadow aligns the same columns again, so a competitor outside the band counts for
neither. The anchor scan treats each converted base as its source (C as T, or G as A), so the
band does not depend on methylation either.

A read whose MAPQ is already 0 is skipped. The cost is +3.2 % user CPU on NA12878 read 1
cut to 20–50 bp single-end, +3.7 % and +4.2 % on pairs with read 1 at 25 bp or both ends
at 30 bp, and +6.4 % on full-length 2×99 bp pairs (median of 5;
[`--meth-mapq-max-len`](#--meth-mapq-max-len-int) trades it against a bias in repeats).

**Measured** on public NA12878 EM-seq (SRR10532145, 2×99 bp, 2 M pairs), read 1
cut to 20–50 bp and aligned single-end with `mem -k 14 -T 18`.
The columns are the share of reads at MAPQ ≥ 20 and the CpG methylation of those
reads minus the mean ENCODE GM12878 WGBS level at the same CpGs (ONT HG001 5mC
agrees within about 0.007):

| read length | `scoring` | `conversion-blind` |
|---|---|---|
| 20 bp | 2.6 %, +0.151 | 0.1 %, +0.002 |
| 25 bp | 10.7 %, +0.113 | 5.3 %, +0.002 |
| 30 bp | 51.9 %, +0.016 | 50.1 %, +0.004 |
| 36 bp | 64.3 %, +0.007 | 63.3 %, +0.002 |
| 50 bp | 68.5 %, +0.003 | 67.7 %, +0.001 |

Why cap MAPQ rather than default to `collapsed`: `genomic`'s full-length placement
gain over `collapsed` comes from its `-B 4`, not from the mirror cell, and the cap
keeps it. On simulated 2×150 bp EM-seq from chr20–22 aligned to hg38 (2.16 M reads;
every read is capped), MAPQ ≥ 20 and
correct is 0.9217 with the cap vs 0.9234 under `genomic` (`collapsed`: 0.9097),
misplaced at MAPQ ≥ 20 is 46 vs 55 per million, and wrong at MAPQ 60 is 8 in both
(`collapsed`: 177).

### ALT projection and conversion-blind MAPQ

Both `--alt-project primary` and `--alt-project keep-alt` use the effective
`--meth-mapq` policy above. Default genomic EM-seq keeps conversion-blind;
explicit `scoring` bypasses the cap. Collapsed scoring normalizes blind to
scoring. Neutral, TAPS and 5-base retain their existing scoring-only policy.
The length rule below is unchanged, including eligibility of both ends when
only one is short enough.

With projection, the shadow starts from source-deduplicated candidates captured
before projection/grouping can discard them. The aligner frees the mirror cell
on each candidate's source path, using that source's reference, interval and
hypothesis. It then projects, groups and selects the repriced candidates
independently. Repricing the regenerated primary CIGAR instead would lose the
ALT-earned evidence. This route does not prune candidates by their relevance
under the real projected scores.

For pairs with an ALT-touching source set on either end, both ends are repriced,
even if the other end is ALT-free. Accepted real mate-rescue discoveries are
copied before real deduplication can discard them; each copy uses its own source
path and rescue-window competitor evidence. Shadow pairing uses the real insert
model, options and tie policy. It does not search from independently selected
shadow anchors. The candidate set is limited to this run's discovered,
source-deduplicated candidates plus accepted real rescue discoveries, not an
exhaustive mirror-free search over seeds, gaps or rescue anchors.

Caps match the actual emitted placement, not a candidate's array index. When
the shadow pairs, each non-ALT record takes the shadow MAPQ of the corresponding
shadow-selected end, even when real pairing falls back to unpaired output. ALT
records, and every record when the shadow does not pair, use the surviving
nonsecondary shadow matches at the same locus and take the minimum if several
match. Each such match counts at the MAPQ the shadow would write for it: a
non-ALT shadow supplementary record is lowered to the shadow's first record, as
in ordinary output (not under `-q`, `-5` or `--hic`), and a shadow supplementary
or ALT record whose chain is repetitive past `--supp-rep-hard-cap` counts as
zero, so it caps the matching real record at zero. A shadow that pairs writes
its ALT record at its single-end MAPQ. An absent, secondary-only or differently
selected placement gives zero.
The cap cannot raise MAPQ or change real selection; conditional `YQ`, mate `MQ`
and `SA` confidence follow the existing emission rules. This is a
source-path-consistent confidence approximation, not a calibrated posterior or
an accuracy guarantee.

Only effective conversion-blind projection snapshots ALT-touching source sets.
Capture is independent of `--meth-mapq-max-len`; that limit controls cap
eligibility, not snapshot allocation. Scoring and normalized collapsed runs do
not capture sources. ALT-free SE and pairs with neither source set touching ALT
keep the existing route. Identity requires fixed batch/cohort and insert-model
inputs; projected reads can change an inferred model for other pairs. Mixed
pairs have no identity guarantee. Existing CPU and methylation-bias measurements
on this page did not measure methylation ALT projection; no whole-genome cost or
biological-accuracy result is available for the combination. See the
[CLI contract](../cli/mem.md#methylation-alt-projection) and
[projected tag semantics](tags.md#tags-after-alt-projection).

### Conversion-blind MAPQ in `aln`

`aln` caps each record's MAPQ at the MAPQ the same run gives with the mirror cell freed as a
conversion, at the same penalties; a locus that wins with the mirror cell free gives a cap
of 0. Each locus is taken at its cheapest row with the mirror cell free among the rows the
search scored there (one per search path and site allele): the row `collapsed` keeps among
them, ties broken as `collapsed` breaks them. That row's cost, mismatches and gaps set the
cap, not those of the row `genomic` keeps, which is the genomically cheapest and can cost
more with the mirror cell free ([#821](https://github.com/fg-labs/bwa-mem3/pull/821)). A row
that `-n` (or the seed's `-k`) dropped only for its mirror mismatches counts too, since with
the mirror cell free it is within the limit, as under `collapsed`; under `--known-snvs` that
includes such a row of the ALT-window search, which can be the only search to reach a
placement with a site's ALT ([#820](https://github.com/fg-labs/bwa-mem3/pull/820)). Accepted
mirror-row CIGAR bytes count cumulatively toward a 64 MiB budget, including rows later
replaced at the same locus. Exceeding that budget makes the strata unknown and the cap 0. So
are they when `aln`'s stock search cuts may leave them different from a mirror-free run's
while a row that could still enter them (at most the mirror-free best plus `-M`) is
unresolved: the search applies a difference ceiling below the strata's own top-2 ceiling
(the fewest mirror-free differences at the mirror-free best, plus one, at most `-n`), or a
`-R` stop ends the search but not a mirror-free run
([#785](https://github.com/fg-labs/bwa-mem3/pull/785)). Once the next score the search would
expand is past the mirror-free best plus `-M`, no such row is left. Where a mirror-free
run's `-R` stop ends it but the search goes on, the strata are taken from the rows the
search had scored at that stop, which are the mirror-free run's; if the search is then left
incomplete (lookup budget, `-m`), they are unknown. A single-end read that `aln` ends on a
saturation certificate ([#786](https://github.com/fg-labs/bwa-mem3/pull/786)) ends there in
both modes; its strata are unknown unless no row that could enter them is left, or it is a
repeat with more than `-R` mirror-free best loci (as at a `-R` stop), and its MAPQ is 0
already unless it is a repeat with one best locus (`-R` below 1). In a pair, an end with
unknown strata gives both ends a cap of 0, even where the pair has an incomplete end.
Placement, CIGAR, `NM`, `MD`, `XA`, the Bismark tags, pairing and mate rescue are unchanged,
so the record is `genomic`'s in every field but MAPQ and, under `--known-snvs`, the `XV:Z`
twin MAPQ. A record whose MAPQ the cap lowered carries the uncapped MAPQ in `YQ:i`, whatever
`--meth-tags` selects. The other confidence fields stay `genomic`'s: `XT:A`, `X0:i`/`X1:i`
and, for paired reads, `SM:i`/`AM:i` (the single-end MAPQs), so filter on MAPQ, not on those
([#816](https://github.com/fg-labs/bwa-mem3/pull/816)).

In `aln` paired-end output, the cap reruns the pairing `collapsed` makes. Each end's
candidates are its mirror-free strata (each locus at its cheapest row with the mirror
cell free, within best cost plus `-M` or without that cut under `-N`, including loci only
those strata keep). Its `--max-occ` gate uses mirror-free counts independently of the
genomic pairing's counts ([#821](https://github.com/fg-labs/bwa-mem3/pull/821)). Each end starts at
the main hit `collapsed` draws among its mirror-free best loci (the same draw, with the
read's seed), at `collapsed`'s single-end MAPQ. The insert size is the one `collapsed`
infers from those single-end selections, batch by batch. An end placed where that
pairing places it is capped at the MAPQ that pairing gives it, any other end at 0. If either
end's mirror-free strata are unknown (a partial mirror table, or strata the cuts may have pruned),
both caps are 0, also for a pair with an incomplete end (see below). An end with more than `--max-occ` mirror-free loci is not paired, as
under `collapsed`: both ends stay at their `collapsed` single-end selections. If the counts fit but
a row the shadow admits has a mirror-free cost too large for the pairing's score field (20 bits),
both caps are 0. An end the `genomic` search leaves unmapped, but whose rows `-n` (or `-k`) dropped
only for their mirror mismatches, is placed as `collapsed` places it, so its mate is still capped by
that pairing. Where `collapsed` then leaves the pair improper, its mate rescue is rerun too (where
stock runs it: not under `-s`), with `collapsed`'s scoring matrix and insert size: a rescue lowers
the anchor's MAPQ as well as placing the mate, so the anchor is capped at that lowered MAPQ, and a
mate the `genomic` run rescues is
capped at the MAPQ `collapsed` gives it where `collapsed` places it there (0 where it places
it elsewhere or leaves it unmapped). Each mapped end can anchor the rescue of the other, so
such a pair costs up to two extra local alignments, one per direction; with `--known-snvs`,
each direction aligns the window as the reference and then once per site allele in it.
A pair with an incomplete end (cap rescue) is not rerun: there both runs give the incomplete
end MAPQ 0 and the anchor its single-end MAPQ or 0. A rescue window past the rescue's
allocation bound, a rescue that cannot be evaluated, a rescued interval that leaves the anchor's
contig, or a rescued cost past the record, each of which would stop a `collapsed` run, gives both
ends 0 instead. Any other failed allocation (such as of the rescue window or the rescued CIGAR)
ends the run, as it does in any `aln` run.
`--known-snvs` twin MAPQs (`XV:Z`) are computed the same way as the record's.

**Measured** on public NA12878 EM-seq (SRR10532145, 2×99 bp, 2 M pairs), read 1
cut to 20–50 bp and aligned single-end with `aln` on an Apple M2 Max (12 cores; macOS, arm64, NEON
tier; clang 21). The columns are the share of
reads at MAPQ ≥ 20 and the CpG methylation of those reads minus the mean ENCODE
GM12878 WGBS level at the same CpGs (ONT HG001 5mC agrees within about 0.007):

| read length | `scoring` | `conversion-blind` |
|---|---|---|
| 20 bp | 1.4 %, +0.141 | 0.2 %, +0.001 |
| 25 bp | 36.8 %, +0.030 | 34.4 %, +0.003 |
| 30 bp | 59.3 %, +0.008 | 58.5 %, +0.003 |
| 50 bp | 72.1 %, +0.003 | 71.5 %, +0.001 |

For `aln` the following is by construction, not a measurement: `aln`'s `genomic` and
`collapsed` share `-M`, so there the single-end cap is the `collapsed` MAPQ from the rows
`genomic`'s search scored. Under `--known-snvs`, the ALT-window search forwards, among the
rows that cover the window's site (a row that misses it is never forwarded), its `genomic`
selections and, at each locus, its cheapest retained mirror-free row (with or without mirror
mismatches, so a cheaper `genomic` row that misses the site does not leave the locus without a
path), including rows over `-n` or `-k` only through mirror mismatches, for the main search
to rescore along their paths.
A window without a search path is still realigned under `genomic` scoring rather than
with the mirror cell free, and one whose alignment breaks `-n`, `-o` or `-e` under
`genomic` counts (mirror mismatches included) is realigned once more with its indels held to
the window's extent, so only that narrow-band result, not the wide one, can be kept; either
way a row `collapsed` would keep there can be missing. The cap
is 0 when a mirror-free locus beats the `genomic` primary, even where a `collapsed` run
would place the read there with a positive MAPQ. A record's MAPQ is the lower of that cap and its `genomic` MAPQ: where
the cap is higher, the record keeps its `genomic` MAPQ.

## `--meth-mapq-max-len INT`

`mem` only.

`--meth-mapq conversion-blind` caps only reads of at most `INT` bases. For a pair, both ends are
capped when either end is that short, since the pairing MAPQ couples them. Longer reads keep the
`scoring` MAPQ unchanged and carry no `YQ:i`. `0`, the default, caps every length.

The pooled bias is a short-read one. Measured as above, with read 1 cut to 60 and 75 bp (the
columns are as in the table above; `collapsed -B 4`, the cap's reference, in the last):

| read length | `scoring` | `conversion-blind` | `collapsed -B 4` |
|---|---|---|---|
| 60 bp | 72.2 %, +0.002 | 71.2 %, −0.001 | 71.3 %, −0.001 |
| 75 bp | 76.3 %, −0.000 | 75.2 %, −0.002 | 75.3 %, −0.002 |

But it does not go away at full length: it moves into repeats. In a twin simulation (2×150 bp
pairs from chr20–22 at about 10×, each fragment simulated once fully CpG-methylated and once
unmethylated with the same sequencing errors, aligned to hg38), the uncapped
MAPQ lets 0.16 % more methylated than unmethylated reads through MAPQ ≥ 20. Pooled that is only
+0.0006, but at CpGs in segmental duplications (GIAB v3.3) the mean bias is +0.006 and 1.9 % of
sites with at least 10 reads are off by more than 0.1. With the cap no site is. So every length is
capped by default. Capping long reads costs CPU (rescoring the competitors of reads in repeats, and
a second pairing decision): +6.4 % user CPU on 2×99 bp pairs (200 k NA12878 pairs; median of 5,
on the host above). Set `INT` (for example 60) to cap only short reads and save that
CPU, at the cost of the bias in repeats.

## `--meth-context {all|cpg}`

Where a methylation conversion is free. `all` (the default, for every chemistry)
frees the conversion at every cytosine, exactly as `--meth-scoring` describes.
`cpg` frees it only at a CpG: a C-to-T change at a cytosine that is not followed
by a G scores as an ordinary mismatch. TAPS and 5-base convert only methylated
cytosines, and in mammals those are almost all CpG, so `cpg` stops the aligner
from tolerating conversions that the chemistry does not produce.

`cpg` is rejected, with the message naming the cause, in three cases:

- under `--meth=emseq` (and its aliases `em-seq`, `bisulfite`), where every
  unmethylated C converts, so conversions are not confined to CpG;
- with `--meth-scoring collapsed`, which also frees reference T against read C,
  a change with no CpG meaning;
- without `--meth`.

The value is required and case-sensitive. Write it with a space or with `=`
(`--meth-context cpg` or `--meth-context=cpg`). Alignment records with `all`
are byte-identical to a run without the option; only the `@PG` `CL:` record
differs, because it records the flag. See
[Conversion details → CpG context](conversion.md#cpg-context---meth-context-cpg)
for the model and [Illumina 5-base](5base.md#choosing---meth-context-cpg) for
measurements and when to choose it.

## `--meth-tags SPEC`

Selects which of the Bismark tags — [`XR:Z`, `XG:Z`, `XM:Z`](tags.md) — are
emitted. **Default: `all`.** A tag that is not selected is never computed, so
deselecting `XM` skips its per-read pass as well as its bytes.

| Spec | Meaning |
|------|---------|
| `all` | emit `XR`, `XG`, `XM` (the default) |
| `none` | emit none of the three |
| `XR,XG` | inclusion list — emit exactly these |
| `^XM` or `-XM` | exclusion — everything except `XM` (`-` needs no shell quoting) |

A spec is either an inclusion list or a set of exclusions (`^XM`, or its `-XM`
synonym below); mixing the two (`XR,^XM`) is rejected rather than given an
arbitrary reading. Tag names are case-insensitive.

```bash
# Drop the methylation call string; keep the strand labels.
# (SAM text, since `--bam` is absent — add `--bam` for a BAM container.)
bwa-mem3 mem --meth --meth-tags '^XM' ref.fa r1.fq r2.fq > out.sam

# Identical, spelled as an inclusion list (no quoting needed).
bwa-mem3 mem --meth --meth-tags XR,XG ref.fa r1.fq r2.fq > out.sam
```

An exclusion may be written `^XM` **or** `-XM`. Prefer `-XM` in scripts: a bare
`^XM` is a *negated glob* in `zsh` with `EXTENDED_GLOB` enabled (the oh-my-zsh
and prezto default), where it expands to every file in the working directory
except `XM`. `bash` and stock `zsh` leave `^` alone, so this bites only some
users — but `-XM` and `XR,XG` need no quoting anywhere.

> **The list is comma-separated, not space-separated.** `--meth-tags XR XG`
> passes only `XR` to the flag; `XG` then becomes the next positional argument,
> i.e. the reference. This is the same *shape* as the `--meth taps` trap above,
> though the cause differs: `--meth` takes an *optional* argument and so
> requires `=`, whereas `--meth-tags` takes a *required* argument and binds the
> first word but not the second.
>
> Both spellings are detected and reported by name:
>
> ```text
> ERROR: 'XG' was taken as a positional argument (the <idxbase> reference), but it looks like
>        the value for --meth-tags and no such file exists.
>        --meth-tags takes ONE comma-separated list, not a space-separated one:
>        write --meth-tags XR,XG (or --meth-tags '^XM'), not --meth-tags XR XG.
> ```
>
> The check fires only when the orphaned token names nothing on disk, so a
> reference genuinely called `taps` or `all` still works.

**Why you would drop `XM`.** It is a read-length string, so it dominates the
aux payload: on a 151 bp EM-seq-style library it is **~33 % of the BAM**
(~155 B/read uncompressed, ~42 B/read at BGZF level 6), while `XR` and `XG`
together cost ~1 B/read. The alignments themselves are unaffected either way —
same records, positions, CIGARs, and scores — but dropping `XM` removes both its
bytes and the per-read methylation-call pass that produces them.

**Why the default keeps it.** `XM` is what makes the BAM directly consumable by
the Bismark family — `bismark_methylation_extractor`, methylKit, methtuple,
DMRfinder, epialleleR. Those tools cannot reconstruct it. Callers that work
from the reference FASTA instead — **MethylDackel** and **biscuit**, the most
common pairing for a bwameth-style BAM — never read `XM`, so `^XM` is free for
them.

The asymmetry is why `all` remains the default: a pipeline that needed `XM` and
silently lost it produces empty or wrong methylation calls, whereas a pipeline
that did not need it merely carries a larger BAM and can opt out with one flag.

## `--set-as-failed {f|r}`

Marks every alignment to the specified strand as QC-failed (`0x200`) regardless
of alignment quality or CIGAR structure.

**Accepted values:**

- `f` — flag all alignments to `f`-prefixed contigs (C→T top-strand projection).
- `r` — flag all alignments to `r`-prefixed contigs (G→A bottom-strand
  projection).

**Effect on records:**

When `--set-as-failed f` (or `r`) is set and a mapped record's strand matches
the specified value, the record's SAM flag has `0x200` set. If `--chimera-qc`
is also active, the chimera heuristic runs on top, possibly clearing `0x2` and
capping MAPQ. QC-fail propagation then spreads the flag to all records in the
read group.

**When to use it:**

Some experimental designs produce reads that are expected to align exclusively
to one strand. Flagging the other strand as QC-failed before downstream
analysis prevents spurious methylation calls from mis-strand alignments. It is
also useful for diagnosing library preparation issues: run once with
`--set-as-failed r` and once without to compare yield on each strand.

> **Warning — All records on the strand are flagged**
>
> `--set-as-failed` is a blunt instrument. It marks every alignment to the chosen
> strand, including correctly aligned reads that simply happened to land on the
> complementary strand due to library structure. Use this flag only when your
> library is expected to be strand-specific.

## `--chimera-qc`

Enables the bwameth.py-style longest-M chimera heuristic. **Off by default**;
this is the Bismark-equivalent posture, since Bismark itself does not apply
this kind of QC heuristic.

When `--chimera-qc` is set, any mapped record whose longest M/=/X CIGAR run
covers less than 44 % of the read length receives:

- `0x200` (QC fail) set.
- `0x2` (proper pair) cleared.
- MAPQ capped at 1.

QC-fail propagation across the read group also applies.

**When to use it:**

The 44 % threshold was calibrated by bwameth.py for standard mammalian whole-
genome bisulfite-sequencing (WGBS) libraries with typical read lengths. Consider
it for chimera-prone supported data. It does not enable
[unsupported library orientations](overview.md#library-orientation).
For Bismark-equivalent output (and most directional EM-seq / WGBS workflows),
leave it off.

It is also useful when benchmarking: comparing `bwa-mem3 --meth` output
against bwameth.py output is cleaner with `--chimera-qc` enabled, since
bwameth.py's chimera logic always runs.

> **Note — Pair-level propagation still applies**
>
> `--chimera-qc` controls only whether the heuristic itself runs.
> `--set-as-failed` is independent: when active, those flags are still set,
> and `meth_bam_group_propagate_qcfail` propagates any `0x200` flags across
> the read group regardless of `--chimera-qc`.

## `--meth-cert-budget INT` (`aln`, single-end)

The SA-lookup budget of a single-end `aln --meth` read verified with saturation certificates
(see [`aln`](../cli/aln.md)), 1-65536, default 4,596: the same budget as reads without
certificates, so default output is unchanged. A larger budget completes more reads whose best
stratum is wide, at a CPU cost. It requires `--meth` and is refused with paired-end input, `-N`
or `--known-snvs`, where no read is verified with certificates
([#836](https://github.com/fg-labs/bwa-mem3/pull/836)).

## Flag interaction summary

| Condition | `0x200` set? | `0x2` cleared? | MAPQ capped? |
|-----------|-------------|----------------|--------------|
| Normal aligned record (no flags; `--meth-mapq scoring`, or outside em-seq `genomic`) | No | No | No |
| `--chimera-qc` triggers (longest M/=/X < 44%) | Yes | Yes | Yes (≤1) |
| `--set-as-failed` strand matches | Yes | No | No |
| Both `--chimera-qc` + `--set-as-failed` active | Yes | Yes | Yes (≤1) |
| `--meth-mapq conversion-blind` (the em-seq `genomic` default), reads of at most `--meth-mapq-max-len` bases | No | No | Yes (to the conversion-blind MAPQ; the original in `YQ:i`) |

## `-M` and split alignments

`--meth` sets `-M` and `-C` unconditionally (bwa has no option that unsets
either), so unlike the scoring defaults these two cannot be overridden.

`-M` changes how a split (chimeric) hit is **flagged**, not whether it is
emitted: supplementary (`0x800`) becomes secondary (`0x100`). The record is
otherwise identical — `SA:Z`, SEQ, QUAL, `NM`/`MD` and the methylation tags are
all retained. So `samtools flagstat` on a `--meth` BAM always reports
`0 supplementary`, and anything selecting split-read evidence by the `0x800` bit
will miss it. Methylation calling is unaffected.

> **Note — on short reads, `-T 40` filters far more split hits than `-M` does**
>
> A split arm covers only part of the read, so its score scales with arm length;
> below `T` it is dropped outright, before `-M` is consulted. On 1M Twist EM-seq
> pairs (75 bp) vs hg38, `--meth` emitted 94 split records against 4039 at
> `-T 30` — and of those 4039, 3945 scored `AS < 40` versus 94 at `AS >= 40`,
> exactly the default-threshold survivors. (`-L 10` accounts for ~18 more.)
>
> The effect shrinks with read length — a 150 bp read splits into ~75 bp arms
> scoring well clear of 40 — though that has not been measured. Passing `-T 30`
> (optionally `-L 5`) alongside `--meth` recovers those dropped split records,
> at the cost of divergence from bwameth placement.
>
> **This is not a substitute for supplementary alignments.** `-M` is still
> unconditional, so the recovered records are flagged secondary (`0x100`), not
> supplementary (`0x800`) — an SV caller that selects split-read evidence by the
> `0x800` bit will ignore them no matter how low `-T` goes. Lowering `-T` is
> useful for manual inspection, or for callers that accept `0x100` records and
> read `SA:Z` directly.

## `-V` reference annotation `XR:Z` is suppressed under `--meth`

`bwa-mem3 mem -V` normally emits the contig annotation as an `XR:Z`
auxiliary field. Under `--meth`, `XR:Z` carries the Bismark
read-conversion direction (`CT`/`GA`) instead. The reference-annotation
`XR:Z` is silently suppressed when `--meth` is active so the two uses
don't collide. There is no flag to override this — `-V` is a no-op for
`XR:Z` under `--meth`. See [tags.md](tags.md).

---

**See also:**
[Overview](overview.md) ·
[Chimera QC and header construction](post-processing.md) ·
[SAM tags: XR, XG, XM](tags.md) ·
[Best Practices → Methylation defaults](../best-practices/methylation.md) ·
[CLI Reference → mem](../cli/mem.md)
