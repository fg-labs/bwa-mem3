# `--alt-project MODE` — let ALT haplotypes decide placement

Off by default. Use it when you align to a reference with ALT contigs (an
index with an `<idxbase>.alt` sidecar, such as GRCh38 with its ALT scaffolds)
and want reads from non-reference haplotypes placed on the primary assembly.
Ordinary ALT-aware mapping selects among primary-assembly hits separately from
marked ALT hits; an ALT contig's placement does not relocate a primary hit.
Without projection, a read that matches an ALT haplotype better still needs a
usable primary-assembly hit to be placed on that assembly. A read with only
usable ALT hits can remain mapped to an ALT contig. `--alt-project` lifts
alignments to ALT contigs onto the primary assembly through the `.alt` CIGAR,
before primary marking, pairing and MAPQ, so the ALT match decides where the
read goes, and writes lifted reads on the primary assembly.

`MODE` is required. The two modes differ only in the ALT hits the lift cannot
describe:

- `primary` drops them, so the output names no ALT contig: no `@SQ`, RNAME,
  RNEXT, `SA` or `XA` does. Use it when downstream tools expect alignments to
  the primary assembly only, in place of ALT-aware mapping followed by a filter
  that removes ALT records.
- `keep-alt` leaves them on their ALT contigs, as ALT-aware mapping writes them,
  and the header keeps every ALT `@SQ`.

The configuration benchmarked in
[#775](https://github.com/fg-labs/bwa-mem3/pull/775) is `primary` with a BED of
the reference's segmental duplications, which keeps ALTs that overlap
duplicated regions from lifting (see [`--alt-project-exclude-bed`](#--alt-project-exclude-bed-file--restrict-which-alt-alignments-lift)
and the placement caveats below):

```bash
bwa-mem3 mem -t 16 --alt-project primary \
    --alt-project-exclude-bed segdups.bed.gz \
    GRCh38_alt.fa R1.fq.gz R2.fq.gz > out.sam
```

Models and filters trained on ordinary alignments may need reevaluation or
retraining on projected alignments.

- Neither mode can be combined with [`-j`](mem.md#-j--treat-alt-contigs-as-primary).
- Both modes support `--meth`, including default genomic EM-seq with
  conversion-blind MAPQ; see [methylation ALT projection](#methylation-alt-projection).
- It deviates from both upstreams
  ([#775](https://github.com/fg-labs/bwa-mem3/pull/775)), so it is a **hard error** with
  [`--compat`](mem-compat.md)
  (overridable via `--compat-allow-divergent`).
- When on, the startup log reports how many ALT contigs lift.

## ALT projection output

A lifted read is written on the primary assembly, aligned to the primary
reference at the lifted position with a band at least as wide as the ALT's
indels need (the lift rules below guarantee the re-alignment has it), so CIGAR,
`NM` and `MD` describe that alignment, ALT insertions and deletions included.
`AS` stays the score that placed the read (the ALT alignment's), consistent with
`XS` and MAPQ, so it can exceed what the CIGAR and `NM` imply. Lifted records
carry `XL:Z:<source-contig>`, naming the ALT contig from which that record was
projected. It names the selected source, not every ALT that supported the
locus, and does not encode the original source interval. Unlifted and
mate-rescued records do not inherit a mate's source. `XA`/`XB` entries keep
their existing format and carry no source provenance.

A lifted hit never appears as an ALT hit, whether it was kept or dropped. When
it replaces a primary-assembly hit, that hit is gone. When it is dropped, the
read loses what the default run writes for the ALT hit: the `pa:f:` tag, the
ALT hit's `XA` entry and, where the default writes the ALT hit as a
supplementary record (a read that runs off the end of the ALT, say), that record
and the `SA:Z` tag linking to it. `XA` and `HN` on the remaining record list and
count the read's other hits, so they can change with the set of hits that remain.

The unlifted ALT hits are those refused by the lift rules, by
`--alt-project-min-gap`, or on a contig with no usable `.alt` line, including
one `--alt-project-exclude-bed` excludes. What each mode does with them:

- `keep-alt` leaves them to ordinary ALT-aware handling: they can be written on
  their ALT contig, and the header still lists every ALT contig. Large ALT
  dictionaries can increase downstream memory use even when few records remain
  on ALTs; deleting `@SQ` lines afterwards is unsafe while records or alignment
  tags still refer to them.
- `primary` drops them right after projection, before primary marking,
  insert-size estimation, mate rescue, pairing and MAPQ. The `@SQ` block lists
  no ALT contig: any supplied with `-H` or in the index's `.hdr`/`.dict` sidecar
  are left out, with a note. The `.alt` decides which contigs are ALT, so `AH`
  on any other `@SQ` is kept, also with a note.

Under `primary`, a read whose primary-assembly hits all score below `-T` is
written as an ordinary unmapped record (placed at its mate when the mate is
mapped), with `OA:Z:RNAME,POS,strand,CIGAR,MAPQ,NM;` describing its best
unlifted ALT hit scoring at least `-T`: the alignment on the ALT contig, POS
1-based, with the MAPQ that hit would have had if the read's ALT hits were its
only hits. That MAPQ does not apply the `--extend-csub` competitor floor (the
score of chains dropped before extension), which only the read's own primary
record gets. In paired-end input, pairing can still write an end whose own
primary-assembly hits all score below `-T` mapped, at a hit that pairs with its
mate's; such an end has no `OA:Z` and is not counted. The run ends by logging
how many read ends were written unmapped with `OA:Z` (each end of a pair counts
once, so a pair with both ends demoted counts 2). `XL:Z` still names a lifted
record's source ALT, a contig the header does not list.

Because the dropped hits no longer compete, the rest of a `primary` run can
differ from `keep-alt` as well: `pa:f:` is never written, the `XA` cap is
[`-h`](mem.md#-h-intint--secondary-alignment-reporting)'s first value (as on an index
without ALT contigs), and the insert-size estimate and mate rescue no longer see
ALT hits. A read whose best match is an ALT region excluded by
`--alt-project-exclude-bed` is unmapped if its own primary-assembly hits score
below `-T` (unless, paired, pairing writes it at a hit that pairs with its
mate's, as above). The excluded ALT stays in the index, so this can happen to
more reads than with an index built without it.

## ALT projection placement caveats

Projection checks whether the `.alt` alignment describes an interval, not
whether it names the correct biological locus. An ALT placed at the wrong copy
of a duplicated region can move matching reads there, so curate ambiguous
placements before use. The `.alt` MAPQ field is not used; MAPQ 255 means
confidence is unavailable, not that the placement is certain. The optional
score-gap guard (`--alt-project-min-gap`) can refuse some ambiguous lifts, but
cannot establish the correct locus when no competing hit was found.

Even a correctly placed ALT can attract reads from another paralog if that
copy's matching haplotype is absent from the reference. Identical read pairs
from different copies cannot be separated by an alignment-score cutoff alone.
Informative mate sequence can resolve some cases, but a larger gap can also
discard useful haplotype evidence. Validate how the reference represents
competing haplotypes as well as each ALT's placement.

## Which `.alt` lines lift

`--alt-project` needs a `.alt` sidecar whose lines carry alignments (RNAME, POS,
CIGAR). A usable line is a primary alignment (no FLAG `0x4`, `0x100` or `0x800`)
of a contig in the index onto a non-ALT contig in the index, with a CIGAR whose
query length equals the contig's and which ends within the target; for a contig
with several usable lines the first wins. Other lines are skipped, and the
startup log counts them by reason. A missing `.alt` file, or one with no usable
line, is an error.

Every usable line lifts, whatever the contig. In bwakit's hs38DH `.alt` that
includes the HLA allele contigs (`HLA-*`) as well as the `_alt` scaffolds. A hit
on an allele contig is lifted to the primary locus its `.alt` line names, so an
allele group whose contigs align to several primary loci (HLA-DRB1's paralogs,
for example) lifts each hit to its own contig's locus, and reads that match an
allele best are written there instead of on the allele contig. HLA typing that
reads hits on the allele contigs needs a run without `--alt-project`.

## Methylation ALT projection

Both `primary` and `keep-alt` accept `--meth` without changing its scoring or
MAPQ defaults. For genomic EM-seq, this command keeps conversion-blind MAPQ:

```bash
bwa-mem3 mem --meth --alt-project primary ref.fa R1.fq R2.fq > out.sam
```

Explicit `--meth-mapq conversion-blind` and `--meth-mapq scoring` are supported.
The latter bypasses the conversion-blind cap; it is not required for projection.
Collapsed scoring normalizes conversion-blind to scoring, since its mirror cell
is already free. TAPS, 5-base and neutral scoring retain their existing
scoring-only MAPQ policy. The existing `--meth-mapq-max-len` rule still applies:
0 caps every length, and a positive limit includes both ends when either end
qualifies. There is no projection-specific length restriction.

For `PREFIX` or `PREFIX.meth`, projection reads **`PREFIX.alt`**, alongside the
original `.ann`/`.amb`/`.pac`, never `PREFIX.meth.alt`. With relocated indexes,
keep the original metadata, original `.alt` and `.meth.*` seed files together at
the relocated prefix. Header enrichment also uses the original prefix's
`.hdr`/`.dict`. The `.alt` usability checks and exclusion-BED constraints above
and below still apply. `--compat` remains incompatible with `--meth`, even with
`--compat-allow-divergent`.

For effective conversion-blind projection, the aligner snapshots source
candidates only for reads whose source set touches an ALT. It reprices those
source paths with the mirror cell free **before** independently projecting,
grouping and selecting the shadow candidates. For a mixed pair, it also reprices
the ALT-free end. Pair selection uses the real insert-size model and includes
accepted discoveries from real mate rescue, with their own rescue-window
competitor evidence. It does not run independent rescue from shadow anchors.
The cap matches the real emitted placement to the independently selected shadow
placement, at the MAPQ the shadow would write there (a shadow supplementary
record's lowered MAPQ included); a missing or differently selected placement
gives a zero cap. It can only lower confidence, not move the real alignment or
raise MAPQ. This is a source-path-consistent approximation conditioned on discovered,
source-deduplicated candidates and real rescue discoveries, not an exhaustive
mirror-free search or a calibrated posterior probability. See
[MAPQ policy details](../methylation/flags.md#alt-projection-and-conversion-blind-mapq).

Placement evidence (`AS`/`XS` and scoring MAPQ) remains source-earned. A lifted
record's CIGAR, `NM`, literal `MD` (default `--md full`) and `XM` are regenerated
against the primary reference under its final genomic hypothesis. Reverse lifts
flip that hypothesis with the alignment orientation while preserving the input
conversion class: `XR` stays `CT` for SE/R1 and `GA` for R2; `XG` follows the final
hypothesis. Context labels follow primary bases, so an ALT-only C over a primary
T produces `XM` `.` rather than an ALT cytosine call. Unlifted `keep-alt`
records use their ALT reference; unmapped records retain `XR` but no mapped-only
`XG`/`XM`. See [projected tags](../methylation/tags.md#tags-after-alt-projection).

In `primary` mode the output dictionary omits ALT contigs. BAM `tid` and `mtid`
are compacted only at serialization; alignment and tag construction still use
original reference IDs. RNAME, RNEXT, `SA` and `XA`/`XB` cannot name omitted
contigs, but `XL` and a demoted read's `OA` preserve source ALT names as
provenance. Native methylation [header rules](../methylation/post-processing.md#sq-headers-come-from-the-original-reference)
still apply; ordinary `-H` dictionary replacement does not apply here.

ALT-free single reads and pairs where neither source set touches an ALT retain
the existing path with no source snapshots. Identity comparisons must hold
batch/cohort inputs and insert-size parameters fixed: projected reads can change
an inferred insert model for other pairs. A mixed ALT/ALT-free pair is repriced
on both ends and has no identity guarantee. Whole-genome cost and biological
accuracy of methylation projection have not been measured.

## ALT projection rules (reference)

- **Lift.** The hit's reference interval is mapped through that ALT's `.alt`
  CIGAR (FLAG 16 flips the strand). It keeps its score and query span. A hit is
  lifted only when the lift describes it: none of it lies in a clip of the `.alt`
  CIGAR (ALT sequence with no primary counterpart), it neither starts nor ends
  inside an ALT insertion (its end would have no primary base to anchor on), at
  least half of it lies in aligned bases, and the alignment to the primary can
  follow the ALT's insertions and deletions inside it. The widest they shift it
  off its diagonal (its excursion) must be at most the band width
  [`-w`](mem.md#-w-int--band-width), at most 1022 bases whatever `-w` is (the most a hit can
  carry; this caps the excursion, not the band), and at most the band the
  re-alignment will use. That band is capped by the hit's length, as for any
  re-alignment: at the default `-A`/`-O`/`-E`, about 35 bases for a 150 bp hit
  and 23 for a 100 bp one when its indels cancel, plus half the net length change
  otherwise, and never below the net length change plus 3. Any other hit stays
  on its ALT contig with ALT-aware handling, as it would without the flag.
- **Group.** Two hits are one locus when their reference intervals overlap by
  more than 95% of the shorter one (the redundancy threshold ordinary
  deduplication uses, so a placement one repeat unit away in a tandem repeat
  stays a separate hit) and their read intervals by more than half of the
  shorter one.
- **Replace.** A lifted hit can replace the primary-assembly hits at its locus
  only if it outscores each of them by more than `-A` times the number of that
  hit's read bases it leaves out (the bases it aligns outside the lifted hit's
  read interval, which the lifted record would soft-clip). So a tie goes to the
  primary assembly. A shorter lifted hit (say, a read that runs off the end of a
  divergent ALT) does not replace a primary-assembly hit that aligns the bases
  it misses unless it beats it by more than those bases are worth, and a lifted
  hit that is clearly better but misses a few clipped end bases does replace it.
- **Keep.** A lifted hit that can replace the primary-assembly hits at its locus
  does, and of two such hits at one locus the higher-scoring one is kept. A
  lifted hit that cannot replace every primary-assembly hit at its locus
  replaces none of them. It is dropped when a hit that is kept (a
  primary-assembly hit or another lifted hit) is at its locus, and kept
  otherwise, for instance when another lifted hit replaced the primary-assembly
  hit it could not. A lifted hit is therefore only ever dropped for a hit kept
  at its locus.
- **Ties between lifted hits.** The `-A` credit applies only when a lifted hit
  would replace a primary-assembly hit. Between two lifted hits at one locus the
  higher score wins, as in ordinary deduplication, with no credit for read bases
  one aligns and the other leaves out. So a primary-assembly hit at the locus can
  change which lifted hit is kept: if the higher-scoring lifted hit cannot
  replace it and a lower-scoring one that aligns more of the read can, the
  lower-scoring one is kept; without the primary-assembly hit, the
  higher-scoring one is. Of two lifted hits that tie on score, position and read
  start, one that can replace the primary-assembly hits at their locus is kept
  over one that cannot; when both can, or both cannot, the one from the ALT
  contig that comes first in the index is kept. The result does not depend on
  the order hits are compared in.
- **Everything else.** Pairs of unlifted hits are left as without the flag, and
  a lifted hit is not merged with a colinear primary-assembly hit it does not
  overlap (the read then has a primary and a supplementary record, as without
  the flag). After projection the pipeline is unchanged. ALT hits that land at
  other loci count as suboptimal hits for MAPQ, pairs are scored with the usual
  insert-size model, and mate rescue searches near the mate's alignment: on the
  primary assembly when that mate is on it, lifted or not, and on the ALT contig
  when the mate's hit stayed there.

## `--alt-project-exclude-bed FILE` — restrict which `.alt` alignments lift

Off by default. With `--alt-project`, an otherwise usable `.alt` line is not
used for projection when its primary footprint overlaps an interval in `FILE`
by at least one base. The footprint is the whole reference span of the line on
its RNAME: from POS (1-based in the `.alt`, so `POS - 1` half-open) through the
bases its `M`, `D`, `N`, `=` and `X` operations consume, including deletions and
skipped regions. `I`, `S`, `H` and `P` do not extend it, and FLAG 16 does not
change it. The whole line is excluded, not individual reads or bases; there is
no padding, score threshold, MAPQ rule or contig-name filter.

Exclusion happens while the `.alt` is read, before a contig's line is chosen.
When a contig has several usable lines, the first line that is not excluded
wins, so a later line for a contig whose first line overlaps the BED is still
used. The result is the lift table you would get from a copy of the `.alt` in
which each overlapping line were marked unmapped. Excluded contigs stay ALT
contigs: the index, the `.alt` file and ALT-aware mapping of their hits are
unchanged, and their hits are handled as without projection. Nothing is written
to the `.alt`, the index or the alignment records; `@PG` keeps the command line,
including the BED path.

`FILE` is BED, plain or gzip-compressed (detected automatically; no tabix index
is needed). It must be a named file, not `-` (stdin), and may be given once.
Each data line needs tab-separated CHROM, start and end; extra columns are
ignored, as are blank lines, `#` comments and `track`/`browser` lines. Start and
end are 0-based half-open decimal integers with `0 <= start <= end`; zero-width
intervals are ignored and counted, and overlapping or adjacent intervals are
merged. CHROM must be a non-ALT contig of the index, named exactly as there
(no `chr` prefix guessing or assembly conversion), and the end must not pass
the contig's length. A primary contig need not have any interval.

Errors, all before any read is aligned:

- the option without `--alt-project`, a repeated option, or a missing, empty or
  `-` argument;
- with a positive `--alt-project-min-gap` or `BWAMEM3_ALT_PROJECT_PAIR_GAP=1`.
  `--alt-project-min-gap 0` is accepted. The experimental controls below are
  not part of a restricted run;
- a file that cannot be opened, read or decompressed (including a truncated
  gzip file), or a malformed line; the message names the file and line;
- a BED file that cannot be read, reported before the index loads;
- a BED with no nonempty interval, or one that excludes no usable `.alt` line:
  either would make the option a no-op, so omit it for unrestricted projection;
- a BED that excludes every usable `.alt` line. Projection would do nothing.
  Running without `--alt-project` gives ordinary ALT-aware mapping, not mapping
  to the primary assembly alone.

When more than one of the last three applies, the first that holds is
reported, in this order: a `.alt` with no usable line in the first place (and
nothing excluded) gives the ordinary `--alt-project` error; then the empty BED;
then the no-effect BED; then the all-excluded BED.

The `-j` and missing-`.alt` errors of `--alt-project` still apply,
and `--compat` refuses it as it refuses `--alt-project` (overridable via
`--compat-allow-divergent`). The startup log names the BED and reports its
nonempty input, merged and zero-width interval counts and the number of usable
`.alt` lines excluded and retained (`excluded=` counts lines seen before a
contig's line is chosen; a line after the chosen one is a duplicate).

**Provenance.** The option records a path, not file contents, and bwa-mem3
carries no exclusion annotation and fetches none. A reproducible run needs a
manifest of SHA-256 digests for the reference FASTA and index files, the `.alt`
and the BED, the bwa-mem3 version, and the command line and environment, plus
the annotation's assembly and release. Editing the BED in place invalidates
that record. Name checks catch some mistakes, but a BED from another assembly
can share contig names. Accuracy evidence for one validated BED and reference
does not carry over to an arbitrary BED, reference or `.alt`; validate a new
combination on independent data before relying on it.

## `--alt-project-min-gap INT` — experimental cross-locus ambiguity guard

Default 0 (disabled). Requires `--alt-project`, even when explicitly set to 0.
For a positive value, an otherwise eligible lift must score **more than**
`INT * -A` above every competing hit at a different locus. Equality refuses
the lift, as does a higher-scoring competitor. With no competitor, the gap
check passes.

Competitors include primary-assembly hits and other geometrically eligible
projections. They must overlap more than half the shorter query interval;
disjoint pieces of a split alignment do not compete. The existing locus
relation is used: reference overlap must exceed 95% of the shorter span and
query overlap must exceed half, on the same contig and strand. Distinct tandem
placements therefore remain competitors. Scores are the existing raw local
alignment scores, without length normalization.

All decisions use the same projected candidate snapshot, before replacement
and grouping, so refusing one lift does not change another lift's competitor
set. Under `keep-alt`, refusal leaves the original ALT hit available for normal
ALT-aware handling; it does not delete the hit, force an unmapped record, or
guarantee the placement of a run without projection. Under `primary`, a refused
hit is dropped like any other unlifted ALT hit, and the rules above apply: a
read whose primary-assembly hits all score below `-T` is written unmapped,
carrying `OA:Z` only if its best unlifted ALT hit scores at least `-T`, except
that pairing can still write a paired end mapped at a hit that pairs with its
mate's. Pairing and MAPQ still follow the usual pipeline. Refusing a projection
can remove its score from primary-locus pair competition, so the selected
placement can change or become more confident.
The guard does not promise to lower MAPQ, and an ALT hit left behind is not a
safe fallback to the correct locus. This guard is experimental: choosing a
larger gap can suppress useful haplotype placements as well as ambiguous ones.
Validate both errors and true-positive retention on independent data before
selecting a value.

## ALT projection tracing and the pair-gap experiment

For read-level debugging, set `BWAMEM3_ALT_PROJECT_TRACE` to an exact QNAME or
comma-separated QNAMEs. With `--alt-project`, stderr reports tab-separated
`[alt-project-trace]` rows for original and projected candidates, geometric
refusals, score comparisons, the first vetoing competitor, and grouping outcomes.
Paired reads also report post-rescue, primary-marked candidates (`paired_input`)
and the selected pair/MAPQ (`paired_result`; -1 denotes the unpaired fallback).
These later stages use their own candidate indices, not projection input indices.
Reference intervals are zero-based, forward, half-open; query intervals retain
the aligner's orientation. Candidate indices refer to the input list, not final
SAM record order. Group kinds are 0 (unlifted), 1 (can replace), and 2 (cannot
replace); `keep` and `output_index` describe projection-stage survivors only.

Tracing does not change alignment decisions. Projection, paired input, and paired
result each admit 64 selected read invocations per process. Under `--meth` with a
seed prune on an index with a `.alt`, a read realigned without the prune is
projected twice: each projection's `begin` row carries `pass=initial` or
`pass=realign`, and the realign's projections, whose result replaces the initial
one, have their own 64 invocations (`phase=3` in their limit marker). Each invocation allows
4096 ordinary rows plus one truncation marker; projection comparison detail has
a separate 512-row cap. Limits are marked in the log. Read IDs distinguish mates
within a batch, not across batches, and worker rows can interleave. Join by QNAME
to final SAM records for emitted placement and MAPQ. The trace does not explain
candidates already pruned upstream. With whole-read
memoization, only representatives reach projection; use `--dedup-reads off` if
a selected duplicate has no trace. Gap 0 still traces candidate comparisons,
but labels the ambiguity gate disabled.

A developer-only alternative, `BWAMEM3_ALT_PROJECT_PAIR_GAP=1`, defers the positive
gap to paired confidence instead of refusing projections. Projection and pair
selection then match gap 0. If the paired alignment beats the independently
selected ends and either selected end is lifted, both MAPQs are capped at
`min(60, round(6.02 * max(0, pair_score - competitor_score - INT * -A) / -A))`.
The competitor score is the greatest of the best alternative pair, the unpaired
score and, with `--extend-csub`, the estimated pair score of a competitor whose
chains were pruned before extension, so that estimate can set the competitor score
and lower the cap. This cap only lowers MAPQ; it does not change placement or
alignment scores. Ordinary selected pairs, single-end reads, and unpaired
fallbacks receive no extra cap. It is a development experiment, not a calibrated
mapping-error probability or a validated accuracy improvement. A lower MAPQ can
remove useful evidence from downstream callers even when placement is unchanged.

---

**See also:**
[CLI Reference — mem](mem.md) ·
[Methylation Reference — Flags](../methylation/flags.md#alt-projection-and-conversion-blind-mapq) ·
[Equivalence with bwa-mem2](../whats-different/equivalence.md)
