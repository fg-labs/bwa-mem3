# Conversion Details (C→T, G→A)

Bisulfite sequencing converts unmethylated cytosines to uracil (read as thymine
after PCR). `bwa-mem3 --meth` uses a C→T / G→A projection to **find seeds**, but
— unlike a classic 3-letter aligner — it then scores and reports against the
original 4-letter reference. This page describes what gets projected, where, and
how the original bases come back for scoring and output.

## What gets projected (for seeding only)

For [directional input](overview.md#library-orientation), seeding projects reads as follows:

- **R1** (read 1): every `C` is replaced with `T` (input hypothesis `CT`).
- **R2** (read 2): every `G` is replaced with `A` (input hypothesis `GA`).

Single-end mode uses the R1 (`C→T`) rule for all reads.

This projection is applied **only to the copy of the read used for seeding**. The
`.meth` doubled seed index built by `bwa-mem3 index --meth` holds two projections
of each chromosome:

- `f`-prefixed contigs (e.g. `fchr1`): the chromosome with every `C` → `T`.
- `r`-prefixed contigs (e.g. `rchr1`): the chromosome with every `G` → `A`.

Seed hits are remapped from the converted contigs to original coordinates.
The conversion hypothesis and the hit's strand determine the scoring matrix.
`XR:Z` records the input read conversion (`CT` for R1/single-end, `GA` for R2), while `XG:Z`
records the aligned genome conversion strand. See [SAM tags](tags.md) for their
relationship on forward and reverse alignments.

> **Key difference from bwameth / 3-letter aligners**
>
> A classic 3-letter aligner *also* converts the reference and the read, then
> scores in collapsed space — so a real C/T or G/A variant is invisible. Here the
> projection is used only to locate seeds; **extension and scoring run on the
> original bases against the original reference** (next sections). That is what
> lets `--meth-scoring genomic` tell a real variant apart from a conversion.

## Where projection happens

Seed projection runs inside `src/fastmap.cpp` in the `meth_mode` ingest block,
right after sequence parsing. It writes the projected bases into the in-memory
seeding buffer; the original FASTQ is never rewritten.

Before projecting, the original sequence is preserved on a first-class per-read
field, `bseq1_t.meth_orig_seq`, and the conversion direction on
`bseq1_t.meth_base_ot`. (Earlier versions carried both on the read comment as
`YS:Z`/`YC:Z`; neither is written any more, and under `--meth` a `YS:Z` or `YC:Z`
in a FASTQ comment is filtered from the output rather than read.)

## Scoring against the original reference

After seeds are remapped to original coordinates with their OT/OB hypothesis,
`bwa-mem3` extends and scores the **original** read against the **original**
4-letter reference window using the per-strand asymmetric matrix:

- **OT** frees ref-`C` × read-`T` (the expected unmethylated C→T conversion).
- **OB** frees ref-`G` × read-`A` (the expected bottom-strand G→A conversion).

Under `--meth-scoring collapsed` (opt-in) the mirror
cell is freed too (ref-`T` × read-`C`, ref-`A` × read-`G`), so C/T and G/A are
interchangeable and placement approximates bwameth's (some `POS` values differ;
see [bwameth.py drop-in mapping](bwameth-mapping.md)). Under `--meth-scoring genomic` (the
`--meth` / `--meth=emseq` default) only the conversion direction is freed, scored as a full match. Under
`--meth-scoring neutral` (the `--meth=taps` / `--meth=5base` default) only the conversion direction
is freed as well, but it scores `0` rather than a match: a converted base is
tolerated, not rewarded. Both `genomic` and `neutral` leave the mirror cell a real
mismatch, so a genuine variant *in that direction* stays a mismatch and `NM`
remains variant-aware; a variant in the conversion direction itself shares the freed
cell with a conversion and is not counted in `NM` in any mode (`MD` lists it);
under `--meth-context cpg` this holds only at a CpG. See
[Overview → `--meth-scoring`](overview.md#three-scoring-modes---meth-scoring) and
[which real variants stay visible](overview.md#which-real-variants-stay-visible).

The seed's own ungapped score is recomputed in the same matrix (not assumed to be
a perfect `len × match`), so under `--meth-scoring genomic` a seed-internal C/T or
G/A variant correctly lowers the alignment score, `AS`, and `MAPQ`. Under
`--meth-scoring collapsed` the mirror cell is freed, so such a variant is scored
as a conversion and does not penalize placement. Under `--meth-scoring neutral` the
mirror cell is a mismatch as in `genomic`, and a seed-internal converted base
contributes `0` instead of a match — so a conversion lowers `AS` relative to
`genomic`, just by less than a mismatch would.

### CpG context: `--meth-context cpg`

Everything above is `--meth-context all`, the default: the conversion cell is
freed at every reference `C` (OT) or `G` (OB). A 5-code matrix cannot do more,
because a cell sees one reference base and not its neighbour. `--meth-context
cpg` frees the cell only at a CpG, and so it scores against a 7-code reference
alphabet:

| Code | Reference base |
|------|----------------|
| `0`–`4` | `A` `C` `G` `T` `N`, as without context |
| `5` (C5) | a `C` whose next base is `G` |
| `6` (G6) | a `G` whose previous base is `C` |

Read codes stay `0`–`4`. Each strand hypothesis gets a 7×7 matrix (row =
reference code, column = read code). Rows and columns `0`–`4` are the 5-code
matrix with **no** cell freed, so a conversion at a plain `C` or `G` is an
ordinary mismatch. Rows C5 and G6 copy the `C` and `G` rows except for one
cell: OT frees C5 × read-`T` and OB frees G6 × read-`A`, each scored as
`--meth-scoring` says (`0` under `neutral`, a match under `genomic`). The mirror
cell is never freed, which is why `cpg` refuses `collapsed`.

Labels are assigned in place, right after each reference window is fetched and
before anything scores it:

- **In the fetch frame.** A reverse-strand window arrives already
  reverse-complemented and is labelled in that orientation. A CpG is its own
  reverse complement, so the same CpG gets the same two labels on either
  strand, and a read aligned to the reverse strand frees exactly the cells
  the forward-strand alignment of the same fragment frees.
- **Past the window edge.** The CpG test reads one base beyond the window (the
  next base for C5, the previous one for G6) from the packed reference, so a
  CpG split by a window edge is labelled as if the window were one base wider.
- **Not across contigs, never at an N.** A neighbour in another contig never
  forms a CpG. The packed reference stores an original `N` as a random base;
  the ambiguity records mark those positions, and an `N` is neither labelled
  nor a CpG neighbour.

Every consumer of the substitution model takes the 7-code alphabet: banded
extension at every SIMD tier and both widths, seed-score recomputation,
deduplication, CIGAR and score regeneration, `NM`/`MD`, the paired-end score
recomputations and mate rescue. The SIMD kernels carry the alphabet as the
plain base plus a per-row CpG flag that gates the one freed cell; their records
are identical to the scalar path at every tier (AVX2, AVX-512BW and NEON).

What changes in the output, and what does not:

- **`NM`** follows the matrix, as always. A conversion at a non-CpG `C` is
  a mismatch under `cpg` and counts toward `NM`; under `all` it does not.
- **`XM:Z`** is unchanged. It still classifies every reference `C` by context
  (`z/Z`, `x/X`, `h/H`) from the read's bases, so a non-CpG conversion still
  shows as an upper-case `X` or `H`. The non-CpG call rate remains the
  chemistry-noise readout.
- **Mate-rescue shortcuts.** The rescue pre-filter and banded rescue model
  5-code matrices, so under `cpg` every rescue window runs the full SIMD
  rescue kernel. Results are unaffected; this is part of `cpg`'s extra run
  time ([measurements](5base.md#choosing---meth-context-cpg)).
- Output with `--meth-context all`, and without `--meth`, is byte-identical to
  a build without the option.

## Sequence restoration in the BAM SEQ field

Methylation callers (MethylDackel, Bismark tools) read the BAM `SEQ` field to see
real `C`/`T` bases, not the projected `T`/`A`. `meth_mem_aln_to_bam` (in
`src/meth_bam.cpp`) restores the original bases before writing each record:

1. The original bases come from `bseq1_t.meth_orig_seq`, which ingest sets for
   every `--meth` read before the in-place conversion.
2. Each base is mapped through `nst_nt4_table`, so case is folded and every byte
   other than `A`/`C`/`G`/`T` in either case (an IUPAC letter such as `Y` or `R`,
   `N`, `.`, `-`) is written as `N`, as plain `mem` writes it. Records with FLAG `0x10` clear
   take the bases in read order through `ACGTN`. That covers forward-aligned
   records (`!p.is_rev`) and also unmapped records, except an unmapped read placed
   at a reverse-strand mate, which inherits the mate's `0x10`.
3. Records with FLAG `0x10` set (`p.is_rev`) take them reverse-complemented
   through `TGCAN`, so a non-`ACGT` byte is `N` here too.
4. If `meth_orig_seq` is absent, the code falls back to the seeding buffer in
   `s->seq`, with the same tables and RC flip.

> **Warning — Soft-clip and supplementary trimming**
>
> When computing the SEQ range for supplementary alignments, the `qb`/`qe`
> boundaries account for soft-clip / hard-clip operations at the CIGAR ends. The
> restoration applies over the same trimmed range, so SEQ length always matches
> the emitted CIGAR.

## QUAL field handling

The QUAL field is taken directly from the original FASTQ (`bseq1_t.qual`) over the
same `[qb, qe)` range and is never modified. Quality scores correspond to the
original base calls.

## Relationship to the reference index

`bwa-mem3 index --meth ref.fa` writes **two** indexes:

- the normal 4-letter index at the bare prefix (`ref.fa.amb`, `.ann`,
  `.bwt.2bit.64`, `.pac`) — used for scoring/extension against the original
  reference, and
- the converted **seed** index `ref.fa.meth.*` (built over a per-strand-converted
  FASTA `ref.fa.meth.fa` with the `f`/`r` doubled contigs) — used only for
  seeding.

Neither index writes an unpacked `.0123`: seeding uses the seed FM-index, and
scoring/extension pac-fetches the original reference's bases from `ref.fa.pac` on
demand. So the original `.0123` (~6.4 GB) is unnecessary and the seed's unpacked
bases are never read (~13 GB) — saving ~19 GB of disk on hg38, while the runtime
RSS reduction comes from avoiding the original `.0123` load (~6.4 GB).

This dual-index layout differs from bwameth.py, which builds a single
`ref.fa.bwameth.c2t` doubled reference and aligns entirely against it. A legacy
bwameth `.bwameth.c2t` index cannot be reused directly — rebuild with
`index --meth` (see [Migrating from bwameth.py c2t](external-c2t.md)).

---

**See also:**
[Overview](overview.md) ·
[bwameth.py drop-in mapping](bwameth-mapping.md) ·
[SAM tags: XR, XG, XM](tags.md) ·
[Migrating from bwameth.py c2t](external-c2t.md) ·
[User Guide → Indexing the reference](../user-guide/indexing.md) ·
[Best Practices → Methylation defaults](../best-practices/methylation.md)
