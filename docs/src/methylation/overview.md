# Methylation Reference Overview

`bwa-mem3 mem --meth` is a single-binary, single-command methylation aligner,
supporting **bisulfite/EM-seq** (the default), **TAPS** (`--meth=taps`), and
**Illumina 5-base** (`--meth=5base`). One `bwa-mem3 index --meth` builds the reference, and one
`bwa-mem3 mem --meth` aligns raw FASTQ to sorted-ready records — no Python, no
piped read-conversion preprocessor, and no separate post-processing script.
`--meth` selects alignment semantics only; the output container is `--bam`'s
job — SAM text by default, BAM with `--bam`.

> **Pick the chemistry.** Every chemistry converts C→T as far as the aligner can
> see, so the same index and scoring serve them all — but TAPS and 5-base
> convert the *methylated* cytosines, which inverts the *meaning* of the
> observed base, so `XM:Z` calls come out backwards if the chemistry is wrong.
> Bisulfite/EM-seq is the default; pass `--meth=taps` for TAPS libraries and
> `--meth=5base` for [Illumina 5-base](5base.md) libraries.
> See [Flags](flags.md#--methemseqtaps5base).

What sets it apart from the classic [bwameth.py](https://github.com/brentp/bwa-meth)
approach is **where the alignment is scored**. bwameth.py converts the reads
*and* the reference into 3-letter (C→T) space and aligns entirely in that
collapsed space. `bwa-mem3 --meth` only uses 3-letter space to **find seeds**;
it then extends, scores, and reports every alignment against the **original
4-letter reference** using a per-strand asymmetric substitution matrix. The
output is in the original alphabet with Bismark-compatible `XR`/`XG`/`XM` tags,
so one BAM serves both methylation calling and — in the variant-aware scoring
modes — variant calling, because a real variant the matrix penalises counts
toward `NM` while a bisulfite conversion does not. The exception is a
variant in the conversion direction itself (a genuine C→T at a reference `C`),
which no single read can tell apart from a conversion — see
[how `NM`/`MD` are computed](#how-nmmd-are-computed-under---meth).

`--meth` adds no divergence to the non-`--meth` path: without the flag, output
is unchanged. As everywhere on this fork, a byte comparison that demonstrates
that must hold the batch partition fixed — compare at the same `-t`, or pass
`-K` to both sides — since batch boundaries feed `mem_pestat` and can move a
small number of records on their own. See
[Equivalence → batch size, `-t`, and why comparisons need `-K`](../whats-different/equivalence.md#batch-size--t-and-why-comparisons-need--k).

## Library orientation

`--meth` supports **directional libraries only**, for every chemistry. It uses
**R1 or single-end: C-to-T (`CT`); R2: G-to-A (`GA`)** as input conversion
hypotheses. These are not fixed genomic mapping strands: either mate can map
to either genomic strand. They describe how the input reads were generated,
not which genomic strand an alignment must occupy.

The chemistry selector (`--meth=emseq`, `--meth=taps`, or `--meth=5base`) sets
methylation-call polarity and the default scoring mode; it neither infers nor
changes library orientation. Check the library preparation protocol and read
layout before alignment. The kit name or a single-cell label alone does not
establish compatibility.

PBAT-style opposite-orientation libraries and non-directional libraries that
require additional conversion hypotheses are **not supported**. This is an
input requirement, not an automatic detection or rejection check: unsupported
reads can still produce alignments, but those alignments are not evidence of
support. For PBAT or scBS-Seq data, use `--meth` only if the actual protocol and
read layout satisfy the directional convention above; otherwise use an
aligner that explicitly supports that orientation.

`--chimera-qc` is only a post-alignment longest-match heuristic. It neither
detects library orientation nor adds PBAT or non-directional support. Changing
scoring modes or QC flags does not add the missing conversion hypotheses.

## How `NM`/`MD` are computed under `--meth`

Under `--meth`, an aligned substitution (a read base aligned to a different
reference base) counts toward `NM` **iff the scoring matrix penalises it**, the
same matrix that drives the DP. The per-strand asymmetric matrix scores the
conversion cell (ref `C` × read `T` on OT, ref `G` × read `A` on OB) as a match
under `collapsed` and `genomic`, and as `0` under `neutral`. In every mode the
matrix does not penalise a bisulfite conversion, so it is not an edit for `NM`
and costs nothing in the alignment score; `neutral` also does not reward it. A
perfectly converted read is `NM:i:0`. Insertions and deletions are not matrix
cells: every inserted and every deleted base still counts toward `NM`, exactly
as without `--meth`.

Under the default `--md full`, `MD` stays literal. It lists every reference
base the read differs from, conversions included. On a record that carries
`SEQ`, `CIGAR` + `SEQ` + `MD` rebuilds the real reference (`samtools calmd`
reproduces it exactly, except across an ambiguous reference base, which `MD`
names as the index's random stand-in) and every converted base can be read off
the record without the reference. A secondary record (flag `0x100`) is written
without `SEQ`, so it cannot be rebuilt this way, and `samtools calmd` skips it.
A perfectly converted read's `MD` names each converted reference `C`
(OT) or `G` (OB), so on EM-seq `MD` names dozens of converted bases per read.
The other modes give up that reconstruction: `--md short` lists only the
mismatches `NM` counts, so an unpenalised substitution (including a real
variant that looks like a conversion) is hidden from `MD`, and `--md none`
drops `MD` entirely (see [`--md`](../cli/mem.md#--md-str--which-md-tag-to-write)).

So under `--meth` with `--md full`, `NM` is smaller than the edit count `MD` and
`CIGAR` imply by the number of columns the matrix frees; on a read where it frees
none, the two are equal. Tools that recompute `NM` from the reference report a
read with at least one freed column as different, and that is expected. On 60,000 simulated
EM-seq pairs (a 900 kb reference with random SNPs and indels, `--meth-scoring
genomic`; arm64, macOS, NEON tier), `samtools calmd` (1.23.1) and Picard
`ValidateSamFile` (3.4.0) both flagged `NM` on the 118,922 of 120,000 records
whose `NM` excludes at least one conversion, while `calmd` left every `MD`
unchanged. Both tools already flagged that `NM` before `MD` became literal.

There is no bisulfite special case in the `NM` code: one definition, "an edit
is what the scoring model penalises", produces both the score and `NM`, so `NM`
automatically tracks whatever `--meth-scoring` selects.

### Which real variants stay visible

The same rule decides that too. Under the variant-aware modes (`genomic`,
`neutral`) the matrix frees *only* the conversion cell, so every penalised
substitution counts toward `NM`, including a C/T or G/A variant in
the **opposite** direction (ref `T` × read `C` on OT, ref `A` × read `G` on OB),
which is what makes the BAM usable for variant calling. But a variant in the
**conversion direction itself** — a genuine C→T SNP at a reference `C` on OT, or
G→A at a reference `G` on OB — lands on that same freed cell and is therefore
*absent* from `NM`: it is byte-indistinguishable from a conversion in a
single read, so no aligner can separate the two. Under `collapsed` the mirror
cell is freed as well, so C/T and G/A variants are hidden from `NM` in both
directions. Under `--meth-context cpg` (`genomic` or `neutral` only) the conversion
cell is freed only at a CpG, so a conversion-direction variant is absent from `NM`
only there; at any other `C` (or `G` on OB) it is a mismatch and counts. `MD` lists
all of them in every mode.

> **This is a deliberate deviation from the SAM specification**
> ([#332](https://github.com/fg-labs/bwa-mem3/pull/332), [#550](https://github.com/fg-labs/bwa-mem3/pull/550)), which defines `NM` as
> the edit distance to the reference. Under `--meth`, `NM` is not literal: a
> converted base is not counted as an edit against a reference base it differs
> from. `MD` is literal, as the specification defines it. Other bisulfite
> aligners differ here. bwameth.py hides conversions in both tags by aligning in
> collapsed space. BISCUIT hides them in `NM` only, which it defines as
> "non-cytosine-conversion mismatches" (the literal value is `NM` + `ZC`), and
> keeps `MD` literal. Bismark hides them in neither: its `NM` is the Hamming
> distance plus indels between the read and the unconverted reference, and its
> `MD` lists every converted base (measured with Bismark v0.24.2 and the v3.1.0
> Rust port on end-to-end alignments of simulated directional reads). `--meth`
> takes the BISCUIT convention (`NM` excludes conversions, `MD` is literal).
> Under `collapsed`, `NM` also excludes C/T and G/A variants in the mirror
> direction, which BISCUIT's `NM` would count. A literal `NM` makes an error-free bisulfite
> library look roughly 20 % divergent on a human genome (about one base in five
> is a converted C) to every downstream `NM` filter and QC metric, so `NM`
> excludes conversions. Hiding them from `MD` as well would buy nothing for
> filtering and would throw away the only per-base record of the conversions,
> so `MD` stays literal. The non-`--meth` path is unaffected and remains
> spec-literal.
>
> A single read cannot distinguish a bisulfite C→T from a real C→T SNP; that
> aliasing is resolved downstream at the pileup. `NM` reports what the scoring
> model treats as divergence rather than adjudicating chemistry against genotype
> base by base.

## Three scoring modes: `--meth-scoring`

Because scoring happens in 4-letter space, `--meth` can choose how lenient to be
about converted bases. This is controlled by `--meth-scoring`:

| Mode | Default? | Matrix | `-B` | Behavior |
|------|----------|--------|------|----------|
| **`collapsed`** | no (opt-in) | frees C↔T *and* G↔A both ways (two cells), each scored as a full match | `2` | bwameth-compatible **placement** — C/T and G/A are interchangeable, so it closely tracks bwameth's collapsed-space mapping. A close approximation, **not** exact: ~1% of records differ in `POS`/`CIGAR`/`MAPQ` on typical WGBS/EM-seq ([full caveat](bwameth-mapping.md)), so re-validate if pinned to a bwameth release. |
| **`genomic`** | **`--meth` / `--meth=emseq`** | frees only the conversion direction (one cell), scored as a full match | `4` | **variant-aware** — the mirror cell stays penalised, so a real C/T or G/A variant scores as a mismatch and counts toward `NM`, making the BAM usable for variant calling. A variant in the conversion direction itself is still not counted in `NM` (under `--meth-context cpg`, only at a CpG), though `MD` lists it ([why](#which-real-variants-stay-visible)). |
| **`neutral`** | **`--meth=taps`**, **`--meth=5base`** | frees only the conversion direction (one cell), scored `0` | `4` | **variant-aware and conservative** — a conversion is tolerated but not rewarded, so a sparse TAPS conversion no longer over-credits a spurious C→T alignment. Real variants count toward `NM` on the same terms as `genomic`; +0.24–0.28 pp placement over `genomic`, measured on 4.07 M simulated TAPS reads against full hg38 across three methylation loads ([full arms and method](taps.md#what---methtaps-changes)). Not for EM-seq / bisulfite, where dense conversions cost short reads their placement ([warning](flags.md#--meth-scoring-collapsedgenomicneutral)). |

The default follows the chemistry: `--meth` and `--meth=emseq` default to
`genomic`, which keeps the mirror cell a mismatch and so gives better-calibrated
MAPQ: on simulated EM-seq (chr20–22 at 2×, 2×150 bp, fully methylated and fully
unmethylated, 1.08 M pairs each, aligned to full hg38 on an Apple M2 Max, arm64 NEON; correct means
the right contig within 10 bp), it places 1.3 pp more reads correctly at
MAPQ ≥ 20 and makes about 20× fewer wrong placements at MAPQ 60 than `collapsed`.
On real Twist EM-seq (5.18 M 2×75 bp pairs, inline UMI trimmed) it leaves 0.5 pp
more reads unmapped and aligns 0.95% fewer bases, mostly reads `collapsed` aligns
only by treating C/T and G/A as interchangeable
([#756](https://github.com/fg-labs/bwa-mem3/pull/756)). Pass
`--meth-scoring collapsed` for bwameth-compatible read placement. `--meth=taps` (and
`--meth=5base`, which is TAPS to the aligner) defaults to `neutral`, because TAPS
conversions are sparse (~3% of cytosines vs ~95% under
EM-seq) and collapsing costs specificity it can no longer repay. An explicit
`--meth-scoring` always overrides the chemistry default.

`collapsed` closely tracks bwameth's placement and emits the same Bismark tags,
but it is a placement drop-in — **not** byte-identical: ~1% of records differ in
`POS`/`CIGAR`/`MAPQ`, so re-validate if you are pinned to a specific bwameth
release. See [bwameth.py drop-in mapping](bwameth-mapping.md) for the full
placement-compatibility caveat, and [TAPS](taps.md) for the `neutral` measurements.

### Where a conversion is free: `--meth-context`

`--meth-scoring` decides what a conversion scores; `--meth-context` decides
where it is allowed. `all` (the default for every chemistry) frees it at every
reference `C`, as the table above describes. `cpg` frees it only at a CpG and
scores a conversion at any other `C` as a mismatch, so it applies to `genomic`
and `neutral` only, and only to the chemistries that convert methylated
cytosines (`--meth=taps`, `--meth=5base`). For EM-seq and bisulfite, where
every unmethylated `C` converts, it is refused, as it is with `collapsed`. See
[Conversion details → CpG context](conversion.md#cpg-context---meth-context-cpg)
for the model and [Illumina 5-base](5base.md#choosing---meth-context-cpg) for
when to use it.

## Pipeline at a glance

The diagram below shows the internal flow when `bwa-mem3 mem --meth` runs. Every
step executes inside the single process; no external programs or temporary files
are required.

```mermaid
flowchart LR
    A[Raw FASTQ\nR1 / R2] -->|project R1 C→T,\nR2 G→A for SEEDING ONLY| B[seed in .meth\ndoubled seed index]
    B -->|remap each seed →\noriginal coords + OT/OB hypothesis| C[extend + SCORE\nORIGINAL read vs ORIGINAL ref\nper-strand asymmetric matrix]
    C -->|--meth-scoring\ncollapsed / genomic / neutral| D[original-alphabet\nalignment]
    D -->|XR/XG/XM Bismark tags\noptional --chimera-qc| E[SAM text by default\nBAM on request]
```

Steps:

1. **Seed projection.** Each read is projected into 3-letter space *for seeding
   only*: R1 has every `C` replaced with `T`, R2 has every `G` replaced with `A`.
   The original bases are preserved on a first-class per-read field
   (`bseq1_t.meth_orig_seq`) and drive scoring and output later. The projection
   is in-memory; the FASTQ is never rewritten.

2. **Seeding against the `.meth` doubled seed index.** The projected read is
   seeded against the converted seed FM-index (`<ref>.meth.*`), which contains a
   C→T projection (`f`-prefixed contigs) and a G→A projection
   (`r`-prefixed contigs) of each chromosome, both in forward coordinates.
   Either read can seed in either genomic orientation; the input conversion
   hypothesis and hit orientation determine which converted copy is compatible.

3. **Seed remap to original coordinates.** Every seed is mapped back to original
   genome coordinates, and the contig prefix it came from sets a strand
   hypothesis: `f` → OT (top strand), `r` → OB (bottom strand). This hypothesis
   selects the per-strand matrix and feeds the Bismark `XG:Z` tag.

4. **4-letter extension and scoring.** The **original** read is extended and
   scored against the **original** 4-letter reference window using the per-strand
   asymmetric matrix (see [`--meth-scoring`](#three-scoring-modes---meth-scoring)).
   OT frees ref-`C` × read-`T` (the unmethylated C→T conversion); OB frees
   ref-`G` × read-`A`. The seed's own true score is recomputed in this matrix too,
   so a seed-internal variant correctly lowers the alignment score rather than
   being assumed a perfect match.

5. **Original-alphabet output.** Records are written against the original
   chromosome names and coordinates, with the original read bases in `SEQ`, plus
   Bismark `XR:Z` (read conversion), `XG:Z` (genome strand), and `XM:Z` (per-base
   methylation call) tags. Optional `--chimera-qc` (off by default, matching
   Bismark) flags chimeric reads. The `@PG ID:bwa-mem3-meth` line records the
   command line. Output is SAM text by default and uncompressed BAM (`wb0`)
   under `--bam`; pipe either directly to `samtools sort`.

## ALT projection

`--meth` supports both `--alt-project primary` and `--alt-project keep-alt`.
Projection remains opt-in. The default genomic EM-seq command keeps its
conversion-blind MAPQ cap:

```bash
bwa-mem3 mem --meth --alt-project primary ref.fa R1.fq R2.fq > out.sam
```

ALT alignments supply placement scores, while the lifted record's CIGAR, `NM`,
literal `MD` and `XM` describe the primary reference under the final hypothesis.
A reverse lift flips the genomic hypothesis and alignment orientation together;
`XR` remains the input conversion (`CT` for SE/R1, `GA` for R2), and `XG` follows
the final genomic hypothesis. Primary context determines `XM`, including `.`
where an ALT cytosine has no primary cytosine counterpart.

Conversion-blind confidence reprices source paths before independent projection,
grouping and SE/PE selection, including accepted real mate-rescue discoveries.
It only lowers MAPQ at the emitted placement. This approximation does not find
all mirror-free alignments or run independent rescue from shadow anchors. See
[MAPQ with ALT projection](flags.md#alt-projection-and-conversion-blind-mapq)
and the [CLI contract](../cli/mem.md#methylation-alt-projection) for effective
policy, length eligibility, ALT-free controls and limits.

`primary` drops unliftable ALT candidates before selection and omits ALT contigs
from the output dictionary; `keep-alt` retains them. `XL` and a demoted read's
`OA` preserve source names even when those contigs are absent from the header.
Both `PREFIX` and `PREFIX.meth` read the original `PREFIX.alt`. Relocated indexes
must keep that file and the original reference metadata alongside the `.meth.*`
seed files. Native methylation [header construction](post-processing.md#sq-headers-come-from-the-original-reference)
still generates the dictionary from original reference metadata, rather than
using ordinary `-H` dictionary replacement.

## Index artifacts

By default, `index --meth` builds a dual-purpose index that also supports ordinary alignment. `--meth-only` omits construction of the ordinary FM-index; it does not change methylation alignment or the doubled seed memory requirement. Use `-p PREFIX` to write elsewhere and pass that prefix to `mem --meth`.

| Artifacts at `PREFIX` | Default `--meth` | With `--meth-only` |
|-----------------------|-----------------|--------------------|
| `.amb`, `.ann`, `.pac` (original reference) | Written | Written |
| `.bwt.2bit.64` (ordinary FM-index) | Written | Omitted |
| `.meth.amb`, `.meth.ann`, `.meth.pac`, `.meth.bwt.2bit.64` (seed index) | Written | Written |
| `.meth.fa` (converted FASTA) | Only with `--keep-meth-fasta` | Only with `--keep-meth-fasta` |
| `.alt`, `.hdr` (applicable source metadata) | Preserved at original prefix | Preserved at original prefix |

Minimal output is seven index files plus applicable metadata; it cannot serve ordinary alignment. Existing index artifacts require `--force` for safe replacement. Conversion is always fresh in unique scratch and removed on success or handled failure unless retained; abrupt termination such as SIGKILL can leave scratch behind. See [index options and lifecycle](../cli/index-cmd.md#--meth-only--omit-the-ordinary-fm-index).

## ALT-aware mapping

`mem --meth` supports ordinary ALT-aware mapping when the original-reference
index prefix has a matching `.alt` sidecar that marks its ALT contigs. Including
ALT sequences in the FASTA alone does not enable this handling. For an index at
`PREFIX`, the sidecar is `PREFIX.alt`, not `PREFIX.meth.alt`. Methylation
indexing preserves applicable source metadata at the original prefix; see the
[index relocation rules](../cli/index-cmd.md#--meth--build-a-methylation-dual-index)
and [rebuild/replacement rules](../cli/index-cmd.md#--force--replace-existing-index-artifacts)
before moving or rebuilding an index.

Primary selection compares primary-assembly hits separately from marked ALT
hits. An ALT duplicate is not another primary-assembly competitor, but this
does not guarantee a particular MAPQ: genuine ambiguity between primary loci
and other MAPQ rules still apply.

The [`--meth-seed-prune`](../whats-different/features.md#--meth-seed-prune-bisulfite-seed-prune)
seed prune stays on with a `.alt`, also under `-j`. A read it leaves with an ALT hit that no
primary-assembly hit of equal or higher score overlaps on the read (by at least `mask_level`,
half by default, of the shorter of the two) is aligned again without the prune, with its mate,
so the prune cannot hide the primary-assembly hit of a read from an ALT copy. On an
EM-seq library (5.18 M read pairs of up to 75 bases, hs38DH; Apple M3 Ultra, arm64 NEON tier, Apple
clang 21, `-t 16`) this realigns 0.24% of reads; see the
[features note](../whats-different/features.md#with-alt-contigs-the-prunes-alt-realign) for the
rule and its cost.

Ordinary ALT awareness does not lift ALT alignments onto the primary assembly
or restrict output to primary contigs. For that, opt into
[`--alt-project keep-alt` or `--alt-project primary`](../cli/mem.md#--alt-project-mode--let-alt-haplotypes-decide-placement);
see [ALT projection](#alt-projection). To disable ordinary ALT-aware handling, use
[`-j`](../cli/mem.md#-j--treat-alt-contigs-as-primary), which treats ALT contigs
as primary under `--meth` too.

## Quick-start commands

```bash
# Index once: builds the normal index at the bare prefix PLUS a .meth seed index.
bwa-mem3 index --meth ref.fa

# Align paired-end FASTQs (genomic scoring, the default).
bwa-mem3 mem --meth -t 16 ref.fa R1.fq.gz R2.fq.gz \
  | samtools sort -o out.bam
samtools index out.bam

# Opt into variant-aware scoring (variants outside the conversion direction stay
# counted in NM; BAM usable for variant calling).
bwa-mem3 mem --meth --meth-scoring genomic -t 16 ref.fa R1.fq.gz R2.fq.gz \
  | samtools sort -o out.bam

# TAPS: --meth=taps sets the TAPS XM:Z polarity and defaults to neutral scoring.
bwa-mem3 mem --meth=taps -t 16 ref.fa R1.fq.gz R2.fq.gz \
  | samtools sort -o out.bam

# Illumina 5-base: same polarity and scoring default as TAPS.
bwa-mem3 mem --meth=5base -t 16 ref.fa R1.fq.gz R2.fq.gz \
  | samtools sort -o out.bam
```

> **Note — scoring defaults**
>
> `--meth` applies `-L 10 -U 100 -T 40 -M -C` in every mode, plus the
> mode-dependent mismatch penalty: `-B 2` for `collapsed`, `-B 4` for `genomic`
> and `neutral`. These mirror bwameth's `bwa mem -T 40 -B 2 -L 10 -CM` (with
> `-U 100` for paired-end). The scoring values (`-B`, `-L`, `-U`, `-T`) can be
> overridden on the command line, in any position relative to `--meth`. `-M` and
> `-C` cannot — bwa has no option that unsets them, so `--meth` applies them
> unconditionally.
>
> These constants are quoted at bwa's default match score (`-A 1`, what bwameth
> runs). Like every other score-derived default, they scale with `-A`: under
> `-A 2` the effective values are `-L 20 -U 200 -T 80` and `-B 4`/`-B 8`.

---

**See also:**
[bwameth.py drop-in mapping](bwameth-mapping.md) ·
[Conversion details](conversion.md) ·
[SAM tags: XR, XG, XM](tags.md) ·
[Chimera QC and header construction](post-processing.md) ·
[Quick start: methylation alignment](../getting-started/quick-meth.md)
