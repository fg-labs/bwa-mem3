# Equivalence with bwa-mem2 (bit-identity)

<div class="warning" style="border:3px solid #2e7d32;border-radius:8px;padding:1rem 1.25rem;margin:1.25rem 0;background:#e8f5e9;color:#1b1b1b;">
<strong style="font-size:1.35em;display:block;margin-bottom:0.4rem;">✅ No alignment record bwa-mem2 emits is changed or removed — and on the cell re-measured for 0.7.1 its primary alignments are reproduced exactly.</strong>
On the drop-in profile (plain <code>bwa-mem3 mem</code>, no flags), release 0.7.1 gives the <strong>same primary alignment as bwa-mem2</strong> for <strong>every</strong> read of the slice re-measured after the parity work landed (1,066,668 records, HG00096 WGS, hg38, x86): identical <code>FLAG</code>, <code>RNAME</code>, <code>POS</code>, <code>MAPQ</code>, <code>CIGAR</code>, <code>AS</code>, and <code>XS</code>. Those record bytes differ by <strong>two additive tags</strong> and nothing else:
<ul style="margin:0.5rem 0 0 0;">
<li><code>MQ:i</code> — mate mapping quality (an extra tag bwa-mem2 never wrote)</li>
<li><code>HN:i</code> — hit count (an extra tag bwa-mem2 never wrote)</li>
</ul>
Strip those two tags and those records are byte-for-byte identical — or pass <strong><code>--compat=bwa-mem2</code></strong> to suppress both at the source (see <a href="#byte-identical-output---compat">Byte-identical output</a>). The <strong>header</strong> is a separate question that these measurements do not cover: on the default path the <code>@PG</code> line names <code>bwa-mem3</code> and bwa-mem3 emits a default <code>@HD</code> line that bwa-mem2 has no code to write at all (<a href="https://github.com/fg-labs/bwa-mem3/issues/288">#288</a>). <code>--compat=bwa-mem2</code> brings the <code>@HD</code> and <code>@SQ</code> blocks to parity as well, leaving only <code>@PG</code> to exclude. Every byte-identity claim measured on this page is about <em>alignment records</em>, not the header block.
<br><br>
<strong>The supplementary gap is now closed.</strong> The residual <strong>+4 supplementary alignments</strong> has been re-measured on <code>e722ed0</code> (a build carrying <a href="https://github.com/fg-labs/bwa-mem3/pull/268">#268</a>) and is <strong>+0</strong>: on <code>wgs-5M</code>, <code>wes-5M</code> and <code>hic-1M</code> the full <em>alignment-record</em> stream is byte-identical to bwa-mem2 v2.2.1 once <code>MQ:i</code>/<code>HN:i</code> are stripped — 22.5 M records including 436 k supplementary alignments. That comparison covers alignment records only, not the header block. What remains open is the genome-wide, multi-sample re-run that would extend this past the cells named on this page. Treat every claim here as scoped to the evidence it cites, not as a guarantee across all inputs and architectures. (The opt-in <code>--fast</code> speed levers are a separate, deliberate deviation — see below.)
</div>

> New here? [Alignment modes: plain, `--compat`, `--fast`](modes.md) is the short, side-by-side
> overview of the three ways to run bwa-mem3; this page is the detailed equivalence audit behind
> the plain and `--compat` claims.

As of **release 0.7.1**, the bwa-mem3 **drop-in profile** (plain `bwa-mem3 mem`, no
extra flags) produces the **same primary alignment** as bwa-mem2 — same `FLAG`,
`RNAME`, `POS`, `MAPQ`, `CIGAR`, `AS`, `XS` — on the data we have re-measured since
the restoration. The **SAM byte stream** is still not a literal byte-for-byte
match: bwa-mem3 emits extra auxiliary tags (`MQ:i`, `HN:i`) that upstream never wrote.
Strip those two tags and the *records* are identical. The header is not covered by that
statement — the `@PG` line names `bwa-mem3`, and the default `@HD` bwa-mem3 writes has no
bwa-mem2 counterpart ([#288](https://github.com/fg-labs/bwa-mem3/issues/288)). This is a change in
posture from earlier releases, which carried three changes that *did* move primary
alignments; all three were reverted for 0.7.1 (see [Restored bwa-mem2 parity
(0.7.1)](#restored-bwa-mem2-parity-071) below).

Two things scope that statement, and both are tracked below rather than assumed away.
The **supplementary** set is now confirmed to match: the extra split alignments were cut
from +239 to +4 by [#257](https://github.com/fg-labs/bwa-mem3/pull/257), and re-measurement on
`e722ed0` (which carries [#268](https://github.com/fg-labs/bwa-mem3/pull/268)) puts it at **+0**
(see [Additional supplementary
alignments](#additional-supplementary-alignments-resolved)).
And the post-restoration evidence base is still narrow, in two different ways: the
**0-divergent-primaries** count comes from a single cell (the 1,066,668-record batch-1 WGS
slice, x86), while the **byte-identity** result spans three cells (`wgs-5M`, `wes-5M`,
`hic-1M`, x86) with a `c6a`/`c8g` cross-architecture check on top. The genome-wide,
multi-sample concordance re-run that would extend either past those cells is still pending.
Read every figure on this page as scoped to the cell it names.

Upstream bwa-mem2 advertises exact equivalence with the original `bwa` — "produces
alignment identical to bwa" and "exact same output as bwa-mem(2)" — and that guarantee
was the right bar for a project whose sole charter was to reproduce `bwa mem` faster.
bwa-mem3 has a broader charter: it adds informative SAM tags, fixes crashes and
undefined behavior, corrects SIMD scoring kernels, and makes tie resolution
deterministic. Where those changes would have moved *which alignment* a read gets, we
have chosen bwa-mem2 output compatibility on the default path; where they are purely
additive (the extra tags), confined to the `@PG` header naming, or strictly opt-in (the
`--fast` speed levers), they remain. This page records exactly where output does and does not match, and gives an auditable
trail back to every merged pull request — both the ones that *introduced* a divergence
and the ones that *restored* parity — so a reader can decide for themselves whether each
difference matters for their workflow.

The short version: on the drop-in profile the **core alignment** — where each read maps
and how, plus its scores — is preserved on essentially every read across every cell we
have measured, and on the cells re-measured after the 0.7.1 restoration it is
preserved exactly. On those records the **SAM byte stream** differs only by the additive
`MQ:i`/`HN:i` tags; the header block is a separate matter (the `@PG` line, and the default
`@HD` — [#288](https://github.com/fg-labs/bwa-mem3/issues/288)). The **supplementary set** is re-confirmed at +0 on `e722ed0`. The **opt-in speed levers** (`--fast` and its constituent flags) are
separately, deliberately *not* byte-identical; they are listed under "What differs" and
described in more depth on the [Correctness fixes](correctness.md), [Performance
improvements](performance.md), and [Features](features.md) pages.

## Restored bwa-mem2 parity (0.7.1)

Three fork-carried changes shipped between 0.5.0 and 0.7.0 each moved **primary**
alignments away from bwa-mem2 on the default path. Each was root-caused to a specific
mechanism and reverted (or repacked) for 0.7.1, pairing every divergence-introducing PR
with the PR that restored parity:

| divergence introduced by | mechanism | restored by |
|---|---|---|
| [#141](https://github.com/fg-labs/bwa-mem3/pull/141) — banded-SW extension opened gaps from the cell max `H` (standard Gotoh) instead of the diagonal `M` | `gscore` inflates upward-only, flipping the `gscore <= score - pen_clip3` local-vs-extend test in `mem_chain2aln` | [#256](https://github.com/fg-labs/bwa-mem3/pull/256) — derive extension gaps from `M` again (bwa-mem2's `bandedSWA` convention) |
| [#123](https://github.com/fg-labs/bwa-mem3/pull/123) — replaced bwa-mem2's partial-order dedup comparator with a strict total order + pdqsort | `mem_sort_dedup_patch`'s merge loop is order-sensitive; a total order picks different survivors among equal-`re` ties, moving `XS`/`MAPQ` and adding split alignments | [#257](https://github.com/fg-labs/bwa-mem3/pull/257) — restore bwa-mem2's `re`-only comparator + introsort outcome on the default path (the pdqsort/total-order sort moves behind `--fast`), plus [#261](https://github.com/fg-labs/bwa-mem3/pull/261) — run pdqsort only when the comparator sees no tie, recovering its speed *with* byte-identity |
| [#174](https://github.com/fg-labs/bwa-mem3/pull/174) — the `--meth` feature appended `int8_t meth_hypothesis` to `mem_chain_t`, growing it 48 → 56 B | klib's kbtree derives node fan-out from `sizeof(key_t)`; the changed fan-out reorders `.pos`-tied chains, regrouping seeds and flipping co-optimal primaries — even on **non-`--meth`** runs | [#268](https://github.com/fg-labs/bwa-mem3/pull/268) — repack `meth_hypothesis` into the existing bitfield word so `sizeof(mem_chain_t)` returns to 48 B (guarded by `static_assert`) |

The reductions were measured per-PR against a real bwa-mem2 v2.2.1 golden (5 M HG00096
WGS pairs, hg38, `-t 16` on both sides so batch boundaries and `mem_pestat` match):
[#256](https://github.com/fg-labs/bwa-mem3/pull/256) removed ~14 divergent primaries
(all `XS`); [#257](https://github.com/fg-labs/bwa-mem3/pull/257) took the residual from
1,501 (0.0150%) to 508 (0.0051%) and the extra supplementary alignments from +239 to +4;
and [#268](https://github.com/fg-labs/bwa-mem3/pull/268), measured on a build that
already carried `#256` and `#257`, took the remaining 54
divergent primaries on a 1,066,668-record batch-1 slice to **0** — every changed record
matching bwa-mem2 exactly, with zero regressions. A combined genome-wide, multi-sample,
cross-architecture concordance re-run to republish the aggregate figures below and
regenerate the [declared divergence catalog](#declared-divergence-catalog) is pending.

> **This is a compatibility choice, not a correctness claim.** Gap-from-`H` is textbook
> Gotoh and what ksw2/minimap2 do; gap-from-`M` is a deliberate bwa idiosyncrasy. `#256`
> chooses bwa-mem2 output compatibility over the convention because bwa-mem3 is a drop-in
> replacement.

## Byte-identical output (`--compat`)

With the primary alignments restored (above), a small set of bwa-mem3-side additions is all
that stands between the drop-in profile and a byte-for-byte match with bwa-mem2 v2.2.1.
`--compat=bwa-mem2` removes exactly those:

```bash
bwa-mem3 mem --compat=bwa-mem2 -t <N> ref.fa R1.fq R2.fq > out.sam
```

| | default | `--compat=bwa-mem2` | bwa-mem2 v2.2.1 | `--compat=bwa-mem` | bwa 0.7.19 |
|---|---|---|---|---|---|
| `MQ:i` | emitted | suppressed | absent | emitted | **present** |
| `HN:i` | emitted | suppressed | absent | suppressed | absent |
| default `@HD` | emitted | suppressed | **none emitted** | emitted | **present** |
| `.hdr`/`.dict` sidecar `@SQ` | honored (`M5`/`AS`/`UR`/`SP`) | ignored → bare `SN`/`LN` (+`AH:*`) | bare `SN`/`LN` (+`AH:*`) | ignored → bare `SN`/`LN` (+`AH:*`) | bare `SN`/`LN` (+`AH:*`) |
| `@PG` | `ID:bwa-mem3` | `ID:bwa-mem3` | `ID:bwa-mem2` | `ID:bwa-mem3` | `ID:bwa` |
| `-u` hit list | `XB:Z` | `-u` refused | no `-u` | `XB:Z` | `XB:Z` |
| `-z` hit-list ratio | `0..FLT_MAX` (default 0.80) | 0.80 only | no `-z`, fixed at 0.80 | `0..FLT_MAX` (default 0.80) | any, unchecked (default 0.80) |
| `MD:Z` | emitted (`--md none` drops it) | emitted (`--md none` refused) | present | emitted (`--md none` refused) | present |

**The two upstreams disagree with each other on half of this table, which is why `--compat`
takes a *target* rather than being a boolean.** `MQ:i` is not a bwa-mem3 invention — bwa
emits it too ([lh3/bwa#330](https://github.com/lh3/bwa/pull/330), merged 2022-03-06);
bwa-mem2 lacks it only because it forked at 0.7.17, before that landed. Likewise **bwa emits
a default `@HD`** ([lh3/bwa#336](https://github.com/lh3/bwa/pull/336), merged 2022-03-06,
shipped in 0.7.18 as `6b18630`) and bwa-mem2 does not, for the same reason. Only `HN:i`
and the sidecar are genuinely bwa-mem3-only, and both targets drop them; every other row is
the fork point showing through, `-u` and `-z` included: bwa added both in 0.7.18, so
`--compat=bwa-mem2` refuses `-u`, and a `-z` other than 0.80, unless `--compat-allow-divergent` is passed
([#690](https://github.com/fg-labs/bwa-mem3/pull/690), [#1007](https://github.com/fg-labs/bwa-mem3/pull/1007)). `bwa-mem` is pinned at **0.7.19** for exactly this reason — a
0.7.17 target would be the `bwa-mem2` column with a different `@PG`.

**Why a bwa target needs no alignment work.** bwa-mem2 v2.2.1 advertises output identical to
bwa 0.7.17, and auditing `git diff v0.7.17 v0.7.19` in lh3/bwa shows the only
output-affecting changes in that range are the additive `MQ:i` and `@HD` above plus the
opt-in `-u` (`XB:Z`) and `-z` (XA drop ratio) flags — **nothing touches seeding, chaining,
extension, pairing, MAPQ or dedup**. So bwa-mem2's claim carries forward to 0.7.19, and the
bwa-mem2 parity restored in 0.7.1 (see above) is bwa parity too. That is what the measured
three-way agreement below reflects, rather than a coincidence of the cells chosen.

**Where the upstreams disagree, each target follows its own.** On a record where bwa and
bwa-mem2 emit different *alignments*, `--compat=bwa-mem` matches bwa and `--compat=bwa-mem2`
matches bwa-mem2 — the table records per-target behavior, which is why both targets can be
right at once. Two such records are known (below); neither is reachable on the cells measured
here, and the rare-event tail is not proven empty — see the statistical-power caveat below.

That is the reason both targets exist as a table rather than a boolean, and the shape is not
hypothetical: bwa-mem2's own tracker carries reports of exactly this kind. The
best-documented one,
[bwa-mem2#5](https://github.com/bwa-mem2/bwa-mem2/issues/5), is the only such report with a
complete reproducer — read `ERR001713.5425457` from NA12878 run ERR001713, which bwa 0.7.17
placed at `6:83350583` (`7S29M`) while the then-current bwa-mem2 placed at `13:102092425`
(`8S28M`). **It was re-run in full on GRCh37+decoy and no longer reproduces.** bwa 0.7.19
still emits its original record byte for byte, and bwa-mem2 **v2.2.1 now agrees with it** —
so the divergence was a bwa-mem2 defect fixed upstream before v2.2.1, not a standing
difference. Both bwa-mem3 targets match their respective upstream on that read exactly.

The class is therefore *narrower* than the tracker suggests, but not empty by proof: the
remaining reports lack the data to reproduce, and the one quantified rate
([bwa-mem2#109](https://github.com/bwa-mem2/bwa-mem2/issues/109): 3 reads in 44.5 B pairs,
which that report states as ~88 B primary reads — **~1 in 29 billion** records) sits far
below the detection floor of anything measured here.

**The denominator for that comparison is not the 323 M records below.** This class is a
disagreement *between the two upstreams*, so only a record on which **both** upstreams were
actually run can exhibit it — and the 314.9 M GRCh38 matrix runs bwa against bwa-mem3, never
against bwa-mem2. The cells carrying both are the 12.4 M three-way records (`hic-1M` and
`wes-5M`, recorded further down this page) plus the 8,116,326-record GRCh37+decoy run above:
**20.5 M records, zero alignment-field disagreements**. By the rule of three — no events in
*n* trials puts the 95% upper bound on the rate at 3/*n* — that bounds the class at **~1 in
6.8 million**, roughly **4,000× coarser** than the reported rate, or about three and a half
orders of magnitude.

**A null result at this scale is not evidence of absence for that class**, and the 323 M
total does not improve the bound: a record on which only one upstream ran cannot exhibit an
upstream-vs-upstream divergence at any rate.

**A second rare-event class is bwa-mem2's own grouping dependence.** Its banded extension
kernels can give a highly divergent pair a different `gscore`/`gtle` depending on which other
pairs share its SIMD lane group, so on those pairs bwa-mem2 v2.2.1's output is a function of its
batch composition and SIMD tier, and differs from itself across tiers. bwa-mem3 never
reproduced bwa-mem2's grouping, so it could already differ from bwa-mem2 there in either
direction. Since [#565](https://github.com/fg-labs/bwa-mem3/pull/565) its extension results
are independent of the grouping under every target, with bwa's `ksw_extend2` as the reference
(see the latent-divergence list below), except a kernel-level `gscore`/`gtle` that no caller reads
(the exact lane stop's clip-bound arm, [#862](https://github.com/fg-labs/bwa-mem3/pull/862), below). No record changed on the cells measured for that
change, so the measurements on this page stand.

**With `--fastq-list` the promise is per row**
([#1048](https://github.com/fg-labs/bwa-mem3/pull/1048)). A row's records are those of a
bwa-mem3 run on that row's FASTQs alone, with the row's read group as `-R` and the same other
options (`--compat`, and `-t` or `-K`, included), so everything this section says of one run,
exceptions included, holds for each row. The upstreams take one input a run, so the header,
which has every row's `@RG` line, has no counterpart in either.
`test/regression/fastq_list_identity.sh` compares rows with runs of their own, under
`--compat=bwa-mem2` too, on a generated reference and reads at `-t 1` and `-t 4`; CI runs it
on Linux x86-64 (an `arch=avx2` build, with the kernels of whichever tier the runner has).

`--compat=<target>` reproduces its target's output, records and header alike (`@PG` excluded), except
where a correctness fix marked "also under `--compat`" in the
[changes catalog](correctness.md#changes-catalog) applies; one of those concerns ordinary input,
interleaved `-p` input with both pairs and unpaired reads ([details](correctness.md#-p-split-a-pair-at-a-batch-boundary-after-an-unpaired-read-pr-971)).
The catalog is not the complete list of exceptions: some are listed only under
[latent, opt-in, or per-architecture divergences](#divergences-that-are-latent-opt-in-or-per-architecture)
below, such as the SAM text record of a read whose quality string holds a NUL byte
([#865](https://github.com/fg-labs/bwa-mem3/pull/865)), and apply under `--compat` too. The exceptions
an ordinary command line can reach are listed under
[Where `--compat` output differs from its target](#compat-exceptions); one is mate rescue at an
insertion gap open of 0, an upstream bug bwa-mem3 does not reproduce. Almost all of
that is output shaping: the targets differ from each other and from the default only in
tags and header, with two exceptions. One separates only the default from both targets: on
`-p` input that mixes pairs and unpaired reads, the targets keep the upstreams' tie-breaks and
the default [does not](correctness.md#smartpe-template-ids). The other is the records where
the two upstreams themselves emit different alignments. bwa-mem2 advertises output
identical to bwa, and two such records are known, both places where its port is not faithful. On each, `--compat=bwa-mem` reproduces bwa,
`--compat=bwa-mem2` reproduces bwa-mem2, and the default path takes bwa's answer, the
principled one (without `--compat`, bwa-mem3 is bwa-mem2 plus bug fixes). First, when the
chain weight filter drops every chain for a read, bwa leaves it unmapped and bwa-mem2 aligns
it from the chain it just rejected ([#310](https://github.com/fg-labs/bwa-mem3/issues/310);
default fixed in [#489](https://github.com/fg-labs/bwa-mem3/pull/489)). The path is
unreachable without `-W` or an `-x pacbio`/`pbref`/`ont2d` preset, since `min_chain_weight`
defaults to 0. Second, the suffix-array sentinel offset
([#469](https://github.com/fg-labs/bwa-mem3/pull/469), below): bwa-mem2 reports a hit whose
SA walk reaches the sentinel row up to a few bases too far left, bwa does not.
`--compat=bwa-mem2` keeps that drop and still uses the seeding walk's SA tags
([#847](https://github.com/fg-labs/bwa-mem3/pull/847)): a unique
match's coordinate is written from its tag, without a second walk, when the tag is at least
the smallest SA value of 1 or more among the first 2^20 sampled rows (every tag when the
sentinel row is itself sampled; under `--low-memory`, the least row-sample value its `.tsa16`
file stores). The walk it replaces would then stop at a
sampled row before the sentinel row and report the tag, so the records are unchanged; a
smaller tag is walked. `test/sa_lookup_sentinel_parity_test.cpp` (Witness 4) and
`test/smem_lockstep_parity_test.cpp` (Case 17) check both sides.

Some bug fixes depart from both targets on purpose, under `--compat` too; the
[divergence list](#divergences-that-are-latent-opt-in-or-per-architecture) marks
each one "all targets including both `--compat` targets". One is the `.alt`
reader: a `.alt` file of bare names whose last line has no final newline now
flags that last name ALT, where bwa 0.7.19 and bwa-mem2 v2.2.1 drop it
([#1009](https://github.com/fg-labs/bwa-mem3/pull/1009)). A whole SAM-format
`.alt` such as GRCh38's is read as before, and one cut off inside a later
record's QNAME flags the same contigs as before and warns. A SAM `.alt` cut off
inside its first QNAME cannot be told from a file of bare names, so it is read
as one and its last line can flag a contig. See
[Methylation ALT projection](#methylation-alt-projection) for what changes and
for how a SAM `.alt` cut off inside its last line is read.

Both targets also stop with an error (exit 1) on three kinds of input where bwa and bwa-mem2 exit 0: paired files with different read counts, SAM, BAM or CRAM read input (for both, see [the latent-divergence list](#divergences-that-are-latent-opt-in-or-per-architecture)) and [malformed reads](#malformed-reads-input).

**Verified** against a real bwa-mem2 v2.2.1 run on hg38: with `@PG` excluded on both sides —
it still names `bwa-mem3` and is unmatchable by construction, see the caveats below — the
header is byte-identical on both the SAM-text and `--bam` paths (3,366 lines, md5
`34dabb50dd7a704866e841d3e5a7f68d` on all three), and the records are byte-identical on the
drop-in profile.

```bash
# records
diff <(samtools view out.compat.bam) <(samtools view out.mem2.bam)
# header, @PG excluded on both sides
diff <(samtools view -H --no-PG out.compat.bam | grep -v '^@PG') \
     <(samtools view -H --no-PG out.mem2.bam   | grep -v '^@PG')
```

Caveats:

- **`@PG` is still emitted**, and still names `bwa-mem3`. Suppressing it would only turn a
  changed line into a missing one, since bwa-mem2 writes its own. It is unmatchable by
  construction anyway — `CL:` embeds the invocation and its paths, so even two bwa-mem2 runs
  from different directories differ. Exclude `@PG` on both sides when comparing.
- **`--compat` and `--fast` are mutually exclusive** — passing both is a hard error.
  `--compat` asks for parity with a pinned upstream; `--fast` deliberately moves alignments
  away from both, so `--fast --compat=bwa-mem2` would produce a diff-clean-looking stream over
  genuinely different alignments. `--compat` is meaningful only on the drop-in profile.
- **`--compat` and `--proper-pair-from-emitted` are mutually exclusive** — passing both is a
  hard error. That flag derives `FLAG` `0x2` from the emitted alignment, which neither target
  does ([#363](https://github.com/fg-labs/bwa-mem3/pull/363)), so the combination asks for
  byte-identity and for a deliberate deviation from it at once.
- **Every other bwa-mem3-only alignment lever is likewise rejected** — a hard error naming the
  offending flags. `--smem-dedup`, `--adaptive-band`, `--max-extend-chains`, `--min-ext-len`,
  `--extend-tie-frac`, `--rescue-kmer`, `--max-rescue-window`, `--supp-rep-hard-cap`, `--seed-order`,
  `--chunk-cap`, `--tie-break name` and `--alt-project` can each change alignments or MAPQ in a way no upstream can
  express, so they cannot coexist with a byte-identity target. So can an `--insert-size-file` ([#970](https://github.com/fg-labs/bwa-mem3/pull/970)) in which FF, RF or RR
  is estimated: the targets' `-I` sets the FR distribution alone, so they cannot be given the others. So can one
  whose FR standard deviation is 0: the targets divide by it (the `-I mean,0` case below), where `mem_pair` counts
  every in-bounds insert at the mean. A file with only FR estimated, with a positive standard deviation, is allowed,
  like `-I`, when `-I` accepts its mean and standard deviation: it is then that `-I` with the
  same four values. An FR row `-I` would refuse (mean ± 4 standard deviations outside the integer range) has no `-I`
  equivalent and is refused too. **`--compat-allow-divergent`** downgrades this (and the
  `--proper-pair-from-emitted` case above) to a warning for a user who knowingly wants the target's
  output conventions with a bwa-mem3 lever engaged; byte-identity is then no longer guaranteed. It does
  not relax `--fast` or `--meth`, which are category errors rather than divergences.
- **`--compat` refuses `--md none`** ([#754](https://github.com/fg-labs/bwa-mem3/pull/754)) — it moves no alignment, but both targets always write
  `MD:Z`, so the stream cannot match them. `--compat-allow-divergent` relaxes it like the levers
  above. `--md short` needs no refusal: it differs from `full` only under `--meth`, which
  `--compat` always refuses.
- **An `-H` path that cannot be opened is an error under `--compat` too**
  ([#1015](https://github.com/fg-labs/bwa-mem3/pull/1015)): `mem` exits 1 before the index load,
  while bwa 0.7.19 and bwa-mem2 v2.2.1 (by inspection of its source, not run) skip the path
  without a message, exit 0 and write output without its header lines. A directory counts as a
  path that cannot be opened; both targets skip it the same way. `--compat-allow-divergent` does
  not relax it. Two older read-side differences remain: a file that opens but then fails to read
  exits 1 with `error reading -H header stream`
  ([#464](https://github.com/fg-labs/bwa-mem3/pull/464)), where both targets keep the lines read
  before the error and exit 0 (by inspection of their source), and a last line without a
  trailing newline is read like any other, where both targets fail an assertion and abort (bwa
  0.7.19 exits 134; bwa-mem2 by inspection of its source). An `-H` file that opens and reads
  cleanly gives the same output as before this change.
- **Contained-seed extension skipping is on by default and byte-identical**, so `--compat` keeps
  it: the compat policy retains every optimization that is byte-identical by construction or
  proven inside a code-enforced envelope. The default staged extension is byte-identical by
  construction: it holds back seeds on an earlier seed's diagonal (on a read longer than 151 bp,
  every seed but its chain's first) and extends a read's remaining held-back seeds only once the
  post-extension containment purge is about to keep one of them (or to enter its fallback scan with
  held-back seeds ahead; on aarch64 a read longer than 151 bp is finished in up to three such
  batches, each but the last extending only the seed it paused on), so a seed is skipped only when
  the purge's own test discards it; the argument reads nothing of the
  scoring. That is the design; the measurements are narrower. Against the previous default (the
  two-wave deferral), the staged extension gave identical records on chr21, E. coli and phiX
  reads on an Apple M2 Max (arm64, NEON tier, Apple clang 21.0.0), in the default mode and under
  `--compat=bwa-mem2`, and, in the default mode with clang 19.1.7, on 5M HG00096 WGS pairs
  (hg38, paired and single-end) on AMD Zen 4 (x86-64, AVX-512BW and forced AVX2), AMD Zen 3
  (x86-64, AVX2), Intel Sapphire Rapids (x86-64, AVX-512BW) and AWS Graviton4 (arm64, NEON). Under `--compat` the
  regression scripts require it to match `--keep-contained-ext` for both targets on
  phiX-derived fixtures in CI (Linux x86_64, AVX2 tier, clang-19). The two-wave deferral it replaced survives only
  under `BWA3_EXT_STAGED=0` and is proven inside an envelope (a monotonicity condition on the
  maximal-gap bound that every non-negative match score meets; the extension driver enforces
  it there). `--keep-contained-ext` still opts out under `--compat`, and the deprecated
  `--skip-contained-ext` is an accepted no-op. The argument for each and the full measured scope
  (workload, host, architecture, and SIMD tier) are documented under
  [`mem` → `--keep-contained-ext`](../cli/mem.md#--keep-contained-ext--opt-out-of-the-contained-seed-extension-skip).
- **The sidecar `@SQ` is skipped, not rewritten.** Outside `--compat` and `--meth` the
  `<prefix>.hdr` / `<baseprefix>.dict` block remains authoritative when it supplies the
  dictionary: its `@SQ` lines are emitted verbatim unless `-H` supplies any `@SQ`, in which
  case the user's block is used instead and the sidecar's is ignored. `--alt-project primary`
  first leaves out every ALT contig's `@SQ` line, from `-H` and the sidecar alike, before
  either writer sees it, so an ALT contig left out that way needs no `AH:*`.
  On those sidecar-honoring paths — the default profile and `--bam` — an index with
  a `.alt` file needs each ALT `@SQ` line it emits to carry `AH:*` itself, because nothing re-derives it from
  the index; see [`@SQ` in Output](../user-guide/output.md#sq) for why, which commands warn,
  and how to regenerate the sidecar. Under **either** `--compat` target the requirement does
  not apply: both ignore the sidecar entirely and generate `AH:*` from the index (the table
  rows above), so a sidecar missing `AH` cannot affect that output. `--meth` does not apply
  it either: it generates every `@SQ` line from the original reference, with `AH:*` on ALT
  contigs, and takes only `M5`, `UR`, `AS` and `SP` from a matching sidecar line (see
  [Methylation ALT projection](#methylation-alt-projection)).
- **`-R` is not accepted on exactly the same lines as the targets.** Two cases are known:
  - An `-R` line with an empty `ID:` (`-R '@RG\tID:\tSM:x'`) is refused under every mode,
    `--compat` included, with `mem` exiting 1 before it writes anything. bwa 0.7.19 and bwa-mem2
    v2.2.1 both accept it, exit 0 and write no `RG:Z` on any record
    ([#1003](https://github.com/fg-labs/bwa-mem3/pull/1003)). Every other `-R` line accepted
    before is still accepted, with byte-identical output by construction (the change only adds
    the refusal).
  - An `-R` value holding a literal TAB character (`-R $'@RG\tID:x\tSM:y'` in bash) is accepted,
    as bwa-mem2 v2.2.1 accepts it; bwa-mem3 inherited this from bwa-mem2 rather than adding it.
    bwa has refused it since 0.7.16
    (`[E::bwa_set_rg] the read group line contained literal <tab> characters`), so under
    `--compat=bwa-mem` such a command line runs and writes output where bwa 0.7.19 exits 1. The
    `@RG` line and the `RG:Z` tags are the same as for the escaped form; the `@PG CL:` value
    replaces each literal TAB with a space ([#54](https://github.com/fg-labs/bwa-mem3/pull/54)).
- **The two targets differ on every mated record — they are not interchangeable.** On a
  4.06 M-pair GRCh37 run, bwa 0.7.19 and bwa-mem2 v2.2.1 differ on **all 8,116,326 records**,
  and on **0** once `MQ:i` is stripped. The alignments are the same; the output surface is not.
  Choosing the wrong target therefore produces a diff on essentially every record that has a
  mapped mate.
- **Evidence base**, stated in full because every claim on this page is scoped to it.
  `--compat=bwa-mem` is validated at **322,978,938 alignment records across two reference
  builds**, every record byte-identical to a real `bwa` 0.7.19 run with the headers matching
  too (`@PG` excluded):

  - **GATK hg38 — 314,862,612 records, 42 cells, 0 differing**, produced by the benchmark
    harness (the per-cell breakdown is linked from
    [Benchmarks](../performance/benchmarks.md#earlier-one-off-measurements)). Seven datasets
    (`sim-wgs-place` 10,724,652 · `sim-wgs-vars` 10,163,754 · `wes-5M` 10,056,288 · `wgs-5M`
    10,030,558 · `panel-twist-5M` 8,100,270 · `hic-1M` 2,381,418 · `sbx-1M` 1,020,162 records
    per cell) × six hosts, `-K 160000000` pinned on both sides. The hosts cover every SIMD
    tier bwa-mem3 ships — `c6a` (AVX2), `c7i` / `c7a` / `m7i` (AVX-512), `c7g` / `c8g` (NEON)
    — with `bwa` built natively for each. Because bwa has had a NEON path since 0.7.18, the
    ARM rows compare ARM-to-ARM directly rather than transitively through an x86 run.
  - **hs37d5 (GRCh37 + decoy) — 8,116,326 records, 0 differing.** The full NA12878
    `ERR001713` FASTQ pair (4.06 M pairs at 36 bp) on one AVX2 host (`r6a`), `-K 10000000
    -t 8`, matching the invocation in [bwa-mem2#5](https://github.com/bwa-mem2/bwa-mem2/issues/5)
    so that the re-run above is faithful to the report it retires.

  `--compat=bwa-mem2` is validated at 22.5 M records (`wgs-5M`, `wes-5M`, `hic-1M`, x86) plus
  full header byte-identity on both the SAM-text and `--bam` paths, and is re-confirmed on the
  hs37d5 cell above. Both targets additionally carry a phiX-scale end-to-end check in
  `test/regression/compat_byte_identical.sh`.

  **Scope limit — the ALT-aware path is untested.** The hg38 build above carries 261 `_alt`
  and 525 HLA contigs but **no `.alt` sidecar**, so `is_alt` is never set and the entire
  ALT-aware branch (ALT primary selection, ALT MAPQ adjustment, `pa:f:`, the `-h INT,INT` cap)
  did not execute in any of those 314.9 M records. That is proven rather than assumed: the
  comparison runs a strict expected-tag allowlist with no `pa` entry and fails by name on an
  unexpected tag, and no `pa:f:` tag — emitted only when the ALT score is positive — appeared
  anywhere in the matrix. That gap is now partly closed in CI rather than only
  documented: `test/regression/alt_pa_parity.sh` builds an ALT sidecar and aligns
  reads sampled from the ALT contig, so `is_alt` → `alt_sc` → `pa:f:` executes on
  every canonical run (see [`pa:f:` renders identically in SAM text and
  BAM](#paf-renders-identically-in-sam-text-and-bam-resolved-2026-08-05)). ALT
  primary selection, ALT MAPQ adjustment and the `-h INT,INT` cap remain
  unmeasured. Two further upstream divergence reports
  ([bwa-mem2#227](https://github.com/bwa-mem2/bwa-mem2/issues/227),
  [bwa-mem2#61](https://github.com/bwa-mem2/bwa-mem2/issues/61)) are specifically about ALT
  handling, and nothing on this page covers them.

  > An earlier revision of this page and of `src/compat_target.cpp` stated that bwa-mem3 and
  > bwa differed on 224 of 63,583 records. **That figure is retracted** — it was measured
  > against a baseline binary built from a worktree on an unmerged branch 48 commits behind
  > `main`, and the corrected re-run of the same cell found the record stream byte-identical
  > (78,547 records including secondary and supplementary). It is recorded here rather than
  > deleted because it was quoted in a shipped CLI error message.

- **What the bwa comparison covers, and what it does not.** Every measurement above is on the
  default path: short reads at the default `min_chain_weight = 0`, where `mem_chain_flt`'s
  weight filter drops nothing. The 0.7.17..0.7.19 audit behind the `bwa-mem` target likewise
  covered output-affecting changes on that path. The options that set a non-zero
  `min_chain_weight` (`-x pacbio`, `-x pbref`, `-x ont2d` and `-W`) are compared against a
  real bwa 0.7.19 run by `test/regression/preset_bwa_parity.sh`
  ([#375](https://github.com/fg-labs/bwa-mem3/issues/375)), in CI on the canonical
  configuration (Linux x86_64 on a GitHub-hosted `ubuntu-24.04` runner, AVX2 tier, clang-19)
  and also clean on Apple arm64 (Apple M1 Max, NEON tier, Apple clang 21.0.0), at one shape:
  200 simulated HiFi-length reads (10-20 kb, substitutions and 1-3 bp indels, every tenth
  chimeric), 40 exact 35 bp reads and 40 47 bp probe reads from an 8 Mb slice of hg38 chr22,
  plus 2.7k simulated 2x150 pairs at `-W 20`, with `-K 1000000 -t 4` on both sides. `-x ont2d`
  is compared only on those simulated reads, not on nanopore reads. `-x pbref` sets the same
  options as `-x pacbio` in both aligners, so it is the same comparison under another name.
  The whole SAM stream is compared, `@PG` excluded and no tag excluded. The 35 bp reads take
  the all-chains-dropped path at `-x pacbio`, and so do many of the probes at `-W 20` and
  `-x ont2d` (reverting the fix changes 34 and 11 of the 40 on the Apple M1 Max run), so the
  [#310](https://github.com/fg-labs/bwa-mem3/issues/310) fix is now checked against bwa
  itself, not only against a fixture. Everything else is unmeasured against bwa: these
  options at other read lengths and error profiles, real long reads, ONT reads (out of scope;
  a very long read can exhaust the extension buffers at any `-K`,
  [#238](https://github.com/fg-labs/bwa-mem3/issues/238)), a preset with any of its
  parameters overridden, `-x intractg`, and every other non-default option. A divergence
  reachable only there would not show up in any measurement on this page.

`--compat` is for the standard drop-in path only: neither target has a `--meth` mode to be
identical to, so **`--compat --meth` is a hard error** for both. See
[`mem` → `--compat`](../cli/mem.md#--compattarget--byte-identical-output-for-another-aligner)
for the flag reference.

Because `--meth` has no upstream reference to preserve, its default seeding is **not** frozen
the way the plain path is: `--meth` now enables the `--meth-seed-prune=spec30` seed prune by
default ([#441](https://github.com/fg-labs/bwa-mem3/pull/441); see
[features](features.md#--meth-seed-prune-bisulfite-seed-prune)), so its
output is not byte-identical to pre-prune `--meth` releases. This is a deliberate `--meth`-only
default (like the `--fast` levers, but scoped to bisulfite); truth-based accuracy is unchanged
at `mapq ≥ 20` (measured on a 5M-read bisulfite slice, hg38, arm64 NEON tier, clang-19, `-t 16`).
Pass **`--meth-seed-prune=off`** to restore the pre-prune seeding: `off` skips the compaction
entirely, so its seeding — and record stream — is the un-pruned code path by construction. The
`test/regression/meth_seed_prune.sh` regression (run in CI) pins that `--meth-seed-prune=off` and
its `BWAMEM3_METH_SEED_PRUNE=off` env spelling emit byte-identical records, and that the prune
leaves confidently-mapped reads (POS/MAPQ/CIGAR) unchanged.

On an index with a `.alt`, a read the prune leaves with a live ALT hit (one no primary-assembly
hit of equal or higher score overlaps on the read by at least `mask_level`, half by default, of
the shorter of the two, tested on its hits after extension and deduplication, before
`--alt-project` and mate rescue) is aligned again without the prune, with its mate
([#1023](https://github.com/fg-labs/bwa-mem3/pull/1023); reported in
[#908](https://github.com/fg-labs/bwa-mem3/issues/908), item 31, and first addressed in
[#962](https://github.com/fg-labs/bwa-mem3/pull/962); see
[features](features.md#with-alt-contigs-the-prunes-alt-realign)). Each template is then either the
pruned alignment or exactly `--meth-seed-prune=off`'s: with `-I` pinned, its records equal those of
`--meth-seed-prune=off` or of the bare prune (`BWAMEM3_METH_PRUNE_ALT_REALIGN=off`). This changes
`--meth` output only on an index with a `.alt`, and there, with `-I` pinned, only for the
realigned templates (0.24% of reads in the
[features note's run](features.md#with-alt-contigs-the-prunes-alt-realign): an EM-seq library,
5.18 M read pairs of up to 75 bases, hs38DH; Apple M3 Ultra, arm64 NEON tier, Apple
clang 21, `-t 16`). Without `-I` the realigned templates also feed the insert-size estimate, so
other pairs in the batch can change through their proper-pair bounds, and where an automatic
`--extend-mate-concordant` window caps chains (as under `--fast`) the estimate also sets the next
batch's window, so that batch's records can change even where none of its reads was realigned.
Without a `.alt` nothing is realigned, so the output is the bare prune's by construction; the same run without the `.alt` gave
records and header identical to a build without the realign, `@PG` aside. Pinned by `test/regression/meth_seed_prune_alt.sh` and the seed-prune
block of `test/regression/meth_alt_project.sh`.

The prune is gated on `--meth`, so it never runs on the non-`--meth` path. The one line it
shares with that path is the seed-resolve-loop guard, corrected here from `pos < num_smem - 1`
to `smem_ptr < num_smem`: because `smem_ptr == pos + 1` after any read is processed, the two are
identical for every batch with ≥ 2 SMEMs — the entire non-`--meth` path and all normal `--meth`
batches — and diverge only for a batch that prunes down to a single SMEM, where the old bound
skipped the read and dropped it as unmapped. That single-SMEM case is not reachable on the
non-`--meth` path with real reads (they reseed to ≥ 2 SMEMs); the prune makes it routine under
`--meth`. So the non-`--meth` record stream is byte-identical — the prune never runs there, and
the guard fix is a no-op for every ≥ 2-SMEM batch — with the guard fix additionally hardening the
degenerate single-SMEM case. This is backed in CI by a record-level byte-identity regression on
the canonical build: a default (non-`--meth`) run of a deterministic phiX paired-end fixture must
match, byte-for-byte, its `--compat` counterpart with `MQ:i`/`HN:i` stripped — so any perturbation
of the default path fails CI.

`MD` is literal under `--meth` ([#550](https://github.com/fg-labs/bwa-mem3/pull/550)): it lists every base the read differs from, bisulfite
conversions included, so it differs from bwameth.py's collapsed-space `MD` on essentially every
record that carries a conversion. `NM` still excludes conversions, as bwameth.py's does. Only `MD`
changed: on a 900 kb simulated EM-seq set (60,000 pairs with random SNPs and indels; arm64, macOS,
NEON tier), every other field of every record was byte-identical to the previous build under all
three `--meth-scoring` modes, and the non-`--meth` records (`@PG` excluded) were byte-identical on
that set and on phiX. See
[how `NM`/`MD` are computed](../methylation/overview.md#how-nmmd-are-computed-under---meth).
[`--md short` or `--md none`](../cli/mem.md#--md-str--which-md-tag-to-write) opts out of the literal `MD`.
The opt-in combination with ALT projection has a separate
[contract and validation scope](#methylation-alt-projection).
For EM-seq with `genomic` scoring, `--meth` MAPQ (of every read, unless
`--meth-mapq-max-len` limits it) is by default capped at a conversion-blind MAPQ
(`--meth-mapq`): only MAPQ (and the MAPQ that `MQ:i` and `SA:Z` repeat) can drop, a lowered
record's uncapped MAPQ is kept in `YQ:i`, and `--meth-mapq scoring` gives the previous alignment
records byte for byte; the `@PG` line differs because it records the command line
([#817](https://github.com/fg-labs/bwa-mem3/pull/817)). Measured on NA12878 EM-seq (SRR10532145)
against hg38: 400 k single-end reads of 20–50 bp and 200 k pairs (2×99 bp, and with read 1 cut to
25 bp or both ends to 30 bp), on an Apple M2 Max (macOS, arm64, NEON tier) and an AWS Graviton4
(Linux, arm64, NEON tier); without `--meth`, the
same 100 k pairs and 100 k single-end reads were also byte-identical (`@PG` excluded). The
`FG-METH-DIVERGENCE` row in the catalog below is generated from the divergence registry and does
not yet carry this change. The cap re-aligns the rescue window of every rescued mate whose shadow MAPQ it
uses and that has a C (or G) the mirror cell can free, with no skip
([#824](https://github.com/fg-labs/bwa-mem3/pull/824)): a skip bounded by the rescue kernels'
second-best score could miss a column that score's adjacent-column merge drops, which on
AVX-512BW hosts the 16-bit rescue kernel's bound still did, so a rescued mate's MAPQ could be
left too high there and differ between SIMD tiers. Removing it can only lower the MAPQ of such a
mate, now on every tier; with the default rescue, the 200 k NA12878 pairs above (2×99 bp, read 1
at 25 bp, both ends at 30 bp) and four simulated 2×150 bp sets were byte-identical with and
without the skip on an AWS Graviton4 (Linux, arm64, NEON tier), and under `--rescue-kmer` the
MAPQ of a rescued mate can change. Under `--rescue-kmer` (and so `--fast` under `--meth-context cpg`), the cap of a mate found by mate rescue re-aligns
only the K-mer band the rescue SW ran on, not the whole rescue window, so a mate that kept a
methylated C and its fully converted twin get the same MAPQ
([#825](https://github.com/fg-labs/bwa-mem3/pull/825)); without `--rescue-kmer` nothing changes.

Without shadow pairing (a single read, an end the shadow leaves unpaired, or an ALT record), the
conversion-blind cap of an alignment is the MAPQ the shadow would write for it, not its
single-end MAPQ. Where the shadow writes the alignment as a supplementary record behind a
different first record, that record's MAPQ lowers the cap (not under `-q`, `-5` or `--hic`, nor
for an ALT record), and a shadow supplementary record, or a paired shadow's ALT record, whose
chain is repetitive past `--supp-rep-hard-cap` caps at 0. This can only lower MAPQ, and only
where the shadow writes the alignment differently from the real run: its rescoring reorders the
read's first record, it leaves unpaired an end the real run paired, or it zeroes a hard-capped
ALT record the real run writes first. Otherwise the real record's own supplementary rules
already gave the same MAPQ. Measured on NA12878 EM-seq (SRR10532145) against hg38 on an Apple M2
Max (macOS, arm64, NEON tier; clang 21): 200 k single-end reads (read 1 cut to 20–50 bp, `-k 14 -T 18`) were
byte-identical, and of 200 k pairs (2×99 bp, and with read 1 cut to 25 bp) one pair changed in
each set, an end the shadow leaves unpaired lowered from MAPQ 60 to 32 (`YQ:i:60`, with the
mate's `MQ:i` following) ([#869](https://github.com/fg-labs/bwa-mem3/pull/869)).

`--meth-context` ([#663](https://github.com/fg-labs/bwa-mem3/pull/663)) is opt-in and changes
nothing by default: with `all`, or without the option, alignment records are byte-identical to
the previous build (`@PG` excluded). Measured without `--meth` and with `--meth=5base` on
338,790 simulated 2×150 bp chr22 5-base reads on Intel Sapphire Rapids (x86_64, AVX2 and
AVX-512BW, clang 19.1.7) and Apple M2 Max (arm64, NEON, Apple clang 21), where the only arm64
differences were the 67 pairs that [#659](https://github.com/fg-labs/bwa-mem3/pull/659) fixes;
and on three 2 M-pair real TAPS libraries (`--meth=taps`), 2 M pairs of plain WGS and of EM-seq
`--meth` on Apple silicon (arm64, NEON, Apple clang 21), against a build that includes #659.
`test/regression/meth_context_identity.sh` checks `all` against omitting the option in CI, and
against a previous build when one is supplied. Under `--meth-context cpg`, `XA:Z` generation does
not reuse one hit's global alignment for another hit with an equal key when the hit carries a
methylation hypothesis. Such a hit is scored on a CpG-labelled window, and the labels depend on the
reference base on either side of the window and on the contig and `N`-run bounds, which the key
does not hold, so each such hit is regenerated on its own. Every other hit is reused as before.

### Where `--compat` output differs from its target {#compat-exceptions}

`--compat` output is its target's, `@PG` excluded, except in the cases below, which an ordinary
command line can reach. The list is not exhaustive. bwa-mem3 also keeps a number of upstream bug
fixes under every target, `--compat` included. One concerns ordinary input, interleaved `-p` input
with both pairs and unpaired reads
([details](correctness.md#-p-split-a-pair-at-a-batch-boundary-after-an-unpaired-read-pr-971)); the
others change output only on unusual input or scoring (a read base `-`, a mate-rescue window longer
than 32767 rows, and others). Those are the entries marked
"all targets including both `--compat` targets" under
[Divergences that are latent, opt-in, or per-architecture](#divergences-that-are-latent-opt-in-or-per-architecture),
which also carries the last case below. Mate rescue at an effective `-B 128` can differ too, with
ordinary gap costs: bwa's 8-bit rescue (`ksw_u8`) stops early once its best score reaches 127, so a
rescued mate's `XS` and `MAPQ` can differ from bwa
([Correctness → #986](correctness.md#bsw8-mismatch-128)). That is a mate-rescue caveat, separate
from #986's own fix to the arm64 extension kernel, which brings that path into agreement with bwa.
And byte-identity is claimed only at gap costs that fit the alignment kernels' unsigned lanes:
where either `o_ins + e_ins` or `o_del + e_del` reaches 256 on the 8-bit kernel (65536 on the 16-bit
one) that gap's constant wraps, and output can differ at any insertion open
([Correctness → #886](correctness.md#scalar-local-sw-missed-stripe-crossing-insertions-at-an-insertion-gap-open-of-0-pr-886),
[Correctness → #897](correctness.md#mate-rescue-gap-costs)).

- **A lever forced with `--compat-allow-divergent`.** Records can differ; the warning names the
  lever (see the caveats above).
- **An `@HD` in `-H`.** The header differs: the first `@HD` moves to the first line and any later
  one is dropped. Records are unaffected. It warns at the default verbosity; with `-v 1` or `-v 0`
  the header still differs but the warning is suppressed.
- **Mate rescue at an insertion gap open of 0 (`-O x,0`, or `-O 0`).** This one is silent: `-O` is
  the upstreams' own flag, so it is neither refused nor warned about. At an insertion gap open of
  0, the striped local alignment (`ksw_align2`) stops too early and under-scores an insertion that
  continues at least two query bases past a stripe boundary (one that ends on the first base past
  it is still scored right). bwa 0.7.19 runs every mate rescue through it, and so do bwa-mem2
  v2.2.1's builds below AVX-512BW; its AVX-512BW build rescues with batched kswv kernels instead,
  which do not use `ksw_align2`. That is an upstream bug, and bwa-mem3 does not reproduce it in any
  mode, `--compat` included: while both gaps' costs fit the kernel lanes and the rescue score stays
  within 32767, its batched mate rescue always scored these alignments exactly, and
  [#886](https://github.com/fg-labs/bwa-mem3/pull/886) fixed its own copy of the striped kernel.
  So under `-O x,0` a mate the target leaves unmapped can be rescued, or a rescued mate can get a
  different position, CIGAR, `AS`/`XS` or `MAPQ`, and its mate's record changes with it. A positive
  insertion open is unaffected while `o_ins + e_ins` stays below 256 on the 8-bit kernel (65536 on
  the 16-bit one), the default `-O 6` included
  ([#987](https://github.com/fg-labs/bwa-mem3/pull/987)).

The mate-rescue case was measured on 20,000 simulated pairs on a random 60 kb reference, built so
that read 2 can be placed only by mate rescue: read 1 is an exact 150 bp copy, and read 2 is the
reverse complement of the far 150 bp of a 300-500 bp fragment, with a substitution every 10-18
bases (so it has no seed) and 1-4 insertions of 1-15 bases. `--compat=bwa-mem -O 6,0` against bwa
0.7.19 `-O 6,0`, both at `-t 8` on Apple M1 Max (arm64, NEON): 12,452 of 40,000 records differ
(11,085 on the mandatory fields), and bwa leaves 2,718 read 2s unmapped where bwa-mem3 leaves none.
For example, bwa writes one read 2 as unmapped (flag 133), and bwa-mem3 places it as
`94M2I1M1I1M1I1M3I2M5I39M1I1M1I6M5S`, `AS:i:86`. At `-O 6,6` the same comparison is
byte-identical. That is the only cell measured here: the claims for bwa-mem2 v2.2.1 and for the
x86 tiers follow from the shared `ksw_align2` source, and bwa-mem2's AVX-512BW build is expected
not to show the divergence, by inspection of its kswv rescue.

## Degenerate numeric inputs (fail-fast, not silent)

Eight kinds of degenerate command line that upstream bwa/bwa-mem2 accept but then mishandle
are now rejected at parse; for the first two the underlying divides are also guarded defensively
([#460](https://github.com/fg-labs/bwa-mem3/pull/460)).
All eight change behavior **only** on these degenerate inputs (the exceptions, noted in the scoring item and in the last item, refuse a few values that used to run); all valid inputs are
byte-identical — the full byte-identity suite (the `wgs-5M` / `wes-5M` / `hic-1M`
alignment-record streams on x86 with the `c6a`/`c8g` cross-architecture check
described above, plus the CI record-level phiX paired-end regression on the
canonical build) is unaffected, since these guards are no-ops on every
non-degenerate input:

- **`-E 0`** (zero gap-extension penalty): upstream divides by it in
  `cal_max_gap`, and the `(int)` cast of the resulting `inf`/`NaN` is undefined
  behavior that resolves differently per architecture (`INT_MIN` on x86-64,
  saturation on aarch64), so the same command line produced different seed
  windows on the two shipped builds. `-E` now requires a positive integer;
  `cal_max_gap` additionally treats a non-positive penalty as an unbounded gap.
- **`-I mean,0`** (zero insert-size std), and a fixed-insert cohort where
  `mem_pestat` estimates `std == 0`: upstream divides by it in `mem_pair`,
  yielding `NaN` that collapses every pair score to 0 and silently disables
  pair-aware placement. `-I` now requires a positive std; `mem_pair` guards the
  divide (treating `std == 0` as `ns == 0`) so the `mem_pestat` path is safe too.
  It also requires the mean itself: `strtod` reads a missing one (`-I ,50`) as 0,
  which upstream runs with.
- **A negative `-O`** (gap open cheaper than an extension, `o + e < e`): the
  SIMD Smith-Waterman kernels assume a non-negative open: the mate-rescue
  kernels (`kswv`) return scores, ends and suboptimal scores that differ from
  the exact affine-gap DP, the striped `ksw_u8`/`ksw_i16` return differing
  scores on some of the same inputs, and upstream returns those inexact
  results. `-O` now requires non-negative
  integers (`0` stays valid), parsed like `-E`: the old parser silently dropped
  a non-digit second value, so `-O 8,-1` ran with an insertion open of 8, and a
  first value with no digits (`-O ''`, `-O ,1`), which `strtol` reads as a valid
  0, is rejected too ([#554](https://github.com/fg-labs/bwa-mem3/pull/554)).
- **A negative or oversized `-w`** (band width): upstream parses it with
  `atoi` and never checks it, so a negative band turns `cal_max_gap`'s
  `w << 1` cap negative. `-w -1` inverts the reference window and aborts in
  the fetch's range assert; `-w -50` on 100 bp reads lets the banded kernels
  store past the rows they own and still exits 0; `-w -2147483648` segfaults.
  `-w` now requires an integer in `0..536870911` (`-w 0` stays valid), the
  bound being where the widest band arithmetic, `w << 2`, would overflow `int`
  ([#630](https://github.com/fg-labs/bwa-mem3/pull/630)).
- **A scoring the kernels cannot carry** ([#634](https://github.com/fg-labs/bwa-mem3/pull/634)): upstream parses `-A`,
  `-B`, `-d` and `-U` with `atoi` and never range-checks them. The match score
  and the negated mismatch penalty are stored in `int8_t` (the scoring matrix,
  the mate-rescue kernels), so `-A 128` wraps to -128, and `-A 256` (or any
  scoring that wraps the maximum substitution score to 0) makes the AVX-512BW
  mate-rescue kernel divide by zero (SIGFPE); `-A 127` alone scales the default
  `-B` to 508, which wraps to a positive mismatch score. A negative `-d`, or a
  negative `-A` that scales the default z-drop below zero, aborts on the 8-bit
  extension kernel's `zdrop >= 0` assertion. An `-O` + `-E` sum of 2^29 or more
  overflows `int` in the global alignment that builds CIGARs, and a `-U` near
  `INT_MIN` overflows the pairing score. A match score of 0 or less, or a
  negative mismatch penalty, is not computed consistently either: measured on
  200k WGS pairs on AMD Zen 4 (AVX2 and AVX-512BW) and AWS Graviton 4 (NEON),
  `-A 0` with its penalties given died with SIGFPE on both x86 tiers (the
  mate-rescue kernel divides by the maximum substitution score), and `-A -1`,
  `-B -4` and `-B -127` each gave a different set of records on at least one
  tier, with undefined-behaviour overflows in the pairing score and the
  mapping-quality computation. `-A` must now be an integer in 1..127; the
  effective (post-`-A`-scaling) mismatch penalty must be in 0..128; `-d` and
  `-U` must be non-negative; the effective gap open + extension sum must be at
  most 2^29 - 1. Each refusal reports the effective value and the options
  behind it. Every newly refused scoring crashed, wrapped, overflowed or gave
  tier-dependent output before, with one exception that ran consistently: a
  negative `-U` (a bonus for leaving a pair unpaired, which the pairing code
  does not expect).
- **A malformed `-T`** ([#649](https://github.com/fg-labs/bwa-mem3/pull/649)): upstream parses `-T` with `atoi`, so a non-numeric
  value such as `-T abc` becomes 0 and outputs every alignment, a value with
  trailing characters (`-T 30x`) silently keeps its numeric prefix, and a
  value outside `int` wraps. `-T` must now be a complete integer in the `int`
  range; negative values are still accepted.
- **A `-k` outside 1..65535, or a `-k` times `-A` above 65535**
  ([#655](https://github.com/fg-labs/bwa-mem3/issues/655), fixed in
  [#882](https://github.com/fg-labs/bwa-mem3/pull/882)): upstream parses
  `-k` (the minimum seed length) with `atoi`, so `-k 0`, negative values,
  non-numeric values and trailing characters (`-k 19abc`) are accepted. The
  minimum seed length also gates mate rescue, which keeps a Smith-Waterman hit
  whose score reaches it. At `-k 0` this aligner's rescue kept the empty
  score-0 hit of an unalignable mate (an all-`N` read), which became a
  zero-length region that `mem_reg2aln` could not give a CIGAR, and the run
  aborted. The rescue also passes `-k` times `-A` to the kernels in the low 16
  bits of a flag word, as upstream does, so a larger product spills into the
  flag bits above it (`0x10000` selects the 8-bit kernel) and leaves a
  different threshold behind. `-k` must now be a complete integer in
  1..65535, and the effective `-k` times `-A` at most 65535; the refusal names
  both factors and the largest `-k` the effective `-A` allows. Independently,
  the rescue now never turns an empty score-0 hit into a region, which cannot
  change output at any `-k` of 1 or more.
- **A malformed value for any other numeric `mem` option**
  ([#876](https://github.com/fg-labs/bwa-mem3/issues/876), fixed in
  [#984](https://github.com/fg-labs/bwa-mem3/pull/984)): `-m`, `-s`, `-G`,
  `-N`, `-W`, `-K`, `-Q`, `-y`, `-v`, `--min-ext-len`, `--max-extend-chains`
  and `--extend-mate-concordant=INT` were parsed with `atoi`/`atol`, `-r`,
  `-D`, `-X` and `-z` with `atof`, `-h` and `-L` with an unchecked `strtol`,
  and the `--bam=N` level with `atoi`, so `-m abc` ran as `-m 0` and
  `-m 5x` as `-m 5`, both with exit 0. Each is now refused with an `ERROR:`
  line on a negative value; garbage or trailing characters (`5x`, an empty
  value, `--bam=3x`, and `0x10` for an integer); a fraction or exponent where
  an integer is expected (`-m 2.5`, `-K 1e7`); an integer the field cannot
  hold; `inf`, `nan` or a ratio beyond the `float` the option is stored in
  (`-X 1e39`: converting a `double` past `FLT_MAX` to `float` is undefined);
  `-K -1` (use `-K 0` or leave it out for the automatic batch size); and an
  `-h` or `-L` with an empty or malformed part (`-h ,5`, `-L 5,`, `-L 5,-1`).
  `-O`, `-E`, `-h` and `-L` still take any punctuation character between
  their two values, as bwa does (`-L 5;10`), except `.`: bwa documents them as
  `INT[,INT]` but runs `-L 2.5` as `-L 2,5`, and here `2.5` is refused as a
  fraction. Three bounds are tighter than the field: `-y`, a 64-bit field,
  must be at most `2147483647`, because the third seeding round reads it as a
  32-bit value (`-y 4294967316` ran as `-y 20`); `-r` must be at most
  `32768`, so that `-k` times `-r` fits an `int` for every accepted `-k`; and
  `-L` must be at most `536870911` (2^29 - 1), because the extension kernels
  add it to the read's best possible score in an `int` when they size the
  band, and an `-L` near `2147483647` wrapped that sum and collapsed the band
  to 1, so a read that needed a gap was split into clipped records. A `-r`
  above `32768` but below the point where the product overflows (about `1.1e8` at
  the default `-k 19`) re-seeded only seeds longer than 622 kbp, so it
  behaved as off; past that the product overflowed (`-r 1e9` gave the
  re-seeding threshold `INT_MIN` on x86, which re-seeds every seed). `-s -1`
  and `-y -1` meant "no limit" in bwa, which wraps them to a huge value, but
  they already meant 0 in bwa-mem2 and bwa-mem3; ask for a large limit
  instead. A negative `-L` is refused rather than read as a bonus for
  clipping: it takes the clip decision `-L 0` takes, since an end-to-end
  extension never scores above the best clipped one, and its only other effect
  was to narrow the extension band at the read ends, which dropped indels
  there; use `-L 0`. `--extend-mate-concordant=-1` is refused too: bare
  `--extend-mate-concordant` is the auto window. Any `-X` above 1 turns off
  the overlap masking it controls, as in bwa, so the `FLT_MAX` bound changes
  no output. Every value not refused above keeps its meaning.

## Malformed reads input (fail-fast, not silent) {#malformed-reads-input}

bwa and bwa-mem2 read FASTQ through kseq, and both of these damaged inputs pass through them without an error. When bwa-mem3 `mem` reads such a record, under either of its readers (the default one or `--legacy-reader`), it exits 1 with

`malformed FASTQ record or read/decode error in the 1st input (record N)`, or `in the 2nd input (record N)` for the second file of a pair, also when that record is read after the first file has ended.

N is the bad record's number in its own file, counted from 0. (A `.gz` cut short is also a decode error, for which N can be an earlier record; see [`mem` → Read inputs](../cli/mem.md#read-inputs).) On input with no such record, `--legacy-reader` returns kseq's own records, by construction (it reads through kseq), and `test/fr_fastq_diff_test.c` checks on its corpus and fuzz inputs that the default reader returns the same ones.

The check covers the records `mem` reads, not every byte of both files. When one file of a pair ends before the other, `mem` exits 1 with an error that the file `has fewer sequences`, without reading the rest of the longer file, so damage further on in the longer file is not reported (see [the read-count divergence](#divergences-that-are-latent-opt-in-or-per-architecture)). bwa and bwa-mem2 warn and exit 0 there.

- **A FASTQ record cut inside its quality** ([#459](https://github.com/fg-labs/bwa-mem3/pull/459)). kseq returns an error for a `+` line with nothing after it and for a quality string whose length differs from the sequence's, but bwa and bwa-mem2 read every kseq error as the end of the input: they stop there and exit 0 with the records before it.
- **A FASTQ cut before a record's `+` line** ([#874](https://github.com/fg-labs/bwa-mem3/issues/874), first proposed in [#905](https://github.com/fg-labs/bwa-mem3/pull/905), fixed in [#975](https://github.com/fg-labs/bwa-mem3/pull/975)). When a plain-text FASTQ ends inside a record's header or sequence line, kseq returns that record as a sequence with no quality, and bwa and bwa-mem2 align it with QUAL `*` and exit 0. bwa-mem3 applies one rule on top of kseq: once a file has given a record with a `+` line, an `@` record that reaches the end of the input before its own `+` line (cut inside its sequence, at the end of a sequence line, after its header line, inside its header, or right after the `@`) is malformed. Before any record with a `+` line, kseq's reading stands, so a file of `@`-headed records with no `+` lines (FASTA content under FASTQ headers) is read as before; the cost is that a FASTQ whose only record is cut is still accepted, since it cannot be told apart from such a file. An `@` record without a `+` line that the next header ends, not the end of the input, is also read as before, and so is a `>` record. A file cut exactly between two records cannot be detected by any reader. The rule applies to each file of a pair on its own, including the one record of the second file that is read after the first file has ended, and to `-p`, for plain, gzip and BGZF input. `index` reads its reference without this rule.

## What is preserved

The figures in this section were measured **before** the 0.7.1 parity restoration and so
capture the residual drift of the three now-reverted changes ([#141](https://github.com/fg-labs/bwa-mem3/pull/141),
[#123](https://github.com/fg-labs/bwa-mem3/pull/123), [#174](https://github.com/fg-labs/bwa-mem3/pull/174);
see [Restored bwa-mem2 parity (0.7.1)](#restored-bwa-mem2-parity-071)). They are
**pre-restoration measurements**, not a bound on current behavior. The 0.7.1 drop-in profile
measured tighter everywhere it has been re-run: 0 diverging primaries on the batch-1 WGS
slice, and a byte-identical complete alignment-record stream (`MQ:i`/`HN:i` stripped) on `wgs-5M`,
`wes-5M` and `hic-1M` (see
[Additional supplementary alignments](#additional-supplementary-alignments-resolved)) — which
supersedes the `wes-5M` and `wgs-5M` rows below. `panel-twist-5M` has been re-run only for the
cross-architecture check, and `smoke-1M` has not been re-run at all, so those two figures still
stand as written. We ran an empirical concordance check with
the [benchmark suite](../performance/benchmarks.md) at commit `a02fcb4`, comparing
bwa-mem3 against upstream `bwa-mem2` v2.2.1 on x86 hosts across whole-genome, whole-exome,
and panel workloads. **Primary-alignment concordance** — reference name, position, CIGAR,
MAPQ, and placement flags compared per read end — was:

| sample | primary concordance (pre-0.7.1) | primary records |
|---|---:|---:|
| wes-5M | 99.9996% | 10,051,170 |
| wgs-5M | 99.9893% | 9,980,872 |
| panel-twist-5M | 99.9414% | 7,913,324 |

Even before restoration, where each read maps was preserved on essentially every read; the
well-under-0.1% of primary records that differed did so in `MAPQ`, `CIGAR`, or position, and
were accounted for by the deterministic tie-break change ([#123](https://github.com/fg-labs/bwa-mem3/pull/123))
and gap-from-`H`/`sizeof` changes now reverted for 0.7.1. (On the 1M-read `smoke-1M` cell the
pre-restoration figure was 99.946%.) Cross-architecture, the NEON (ARM) and x86 builds came
out byte-identical to each other on these cells — 100.0000% concordance over all records,
supplementary alignments included. Read that as scoped to the cells and builds it was measured
on rather than a standing property: a later `panel-twist-5M` run found exactly one record
differing between `c6a` and `c8g` (see [the cross-architecture
exception](#additional-supplementary-alignments-resolved) below).

### Certified adaptive extension band (default, byte-identical)

The default seed-extension path changed *internally* without changing any emitted
alignment-record field (the `@PG` `CL:` command line excepted). `bwa-mem3 mem` now
runs banded Smith-Waterman extension with a **certified
adaptive band**: it scores each pair at a narrow probe band first and finalizes
only the pairs it can *prove* are already optimal there — every other pair falls
through to the exact full-width ceiling ladder and is scored identically to the
non-adaptive path. The proof is per pair (a gapped alignment reaching diagonal
offset `d` costs ≥ `o_min + d·e_min`, bounding its score by
`h0 + min_len·a − o_min − d·e_min`, which can tie-or-beat the achieved score only
for offsets the probe band already covers), anchored on the achieved score minus
the clip penalty so the query-end score, its coordinate, and the clip-vs-extend
decision are band-invariant too — not just the local maximum. The certificate
bounds the optimal *score* but not the extension kernel's early-termination
heuristics (z-drop, all-zero-row break, band-edge shrink), so the certified band
is applied only inside a conservative parameter envelope (a large enough z-drop
relative to the certifiable band, clip penalties below one gap's cost, a matrix
not scoring above the match reward) and **falls back to the exact full-width
ladder outside it** — making the output byte-identical for any
`-d`/`-L`/`-O`/`-E`/`-A`/`-B`. The result is byte-identical to a full-width
extension: measured md5 of the alignment records (`@PG` `CL:` excepted) is unchanged
on a 1M-read WGS slice (HG00096, hg38, Apple Silicon / NEON tier, clang) at
default parameters and across a `-d`/`-L`/`-O`/`-E`/`-A`/`-B` sweep, and the
opt-out **`--no-band-cert`** (which forces the full-width ladder) reproduces the
same md5 exactly. Every comparison uses an identical `-t` on both runs, so the
batch boundaries — and therefore `mem_pestat` and record order — match between
the two streams being compared (`-t`/`-K` change batching and so must be held
equal across a byte-identity comparison). See
[Features → Certified adaptive extension band](features.md#certified-adaptive-extension-band-default-on---no-band-cert-to-disable).

The probe groups the pairs it can certify into buckets by the band each needs, and runs
each bucket at its ceiling: 8, 16, 24 or 30 (until
[#695](https://github.com/fg-labs/bwa-mem3/pull/695): 4, 8, 12, 16, 20, 24, 28 and 30).
Below the top admissible ceiling a bucket keeps only whole SIMD lane groups and passes its
remainder to the next ceiling, so a pair may run at a wider band than it needs. Ceilings
above the startup probe width of 20 are used only where the envelope still holds at that
width; the widest admissible width, `w_cap`, starts at 20, which the startup check already
proved, and a bucket whose ceiling exceeds `w_cap` runs at `w_cap` (for example the 24
bucket runs at 20 under `-d 68..79` or `-w 30..35` at default scoring). Whatever bucket a
pair lands in, it is certified at the band it actually ran at and otherwise falls through
to the ladder, so the bucketing changes speed only, never a record.

This is distinct from the aggressive, opt-in, *not* byte-identical `--adaptive-band`
narrowing catalogued under [opt-in divergences](#divergences-that-are-latent-opt-in-or-per-architecture).
Until [#540](https://github.com/fg-labs/bwa-mem3/pull/540) the ceiling ladder, with or
without the certificate, also stopped as soon as its band covered the ungapped fast path's
tight-band bound. That could record a narrower band than the full-width ladder and changed `XS`
on a synthetic 306 bp read (no record changed on the WGS and ~250 bp sets measured); see
[Correctness fixes](correctness.md#extension-retry-ladder-stopped-early-on-the-ungapped-band-bound-pr-540).
The ceiling ladder itself also ran up to four rungs where bwa and bwa-mem2 run two, which
could change the alignment of extensions longer than 156 query bases at the default `-w` and
scoring; it now runs upstream's two (see [Correctness fixes](correctness.md#extension-retry-ladder-ran-four-rungs-where-upstream-runs-two-pr-543)).
The ungapped fast path that skips the ladder for near-diagonal extensions also reported a
different clip or score than the kernel at `-L 0`, at gap costs admitting a second mismatch
after a tie, at a small `-d`, and at `-w` below 2; it now matches the kernel across the
`-A/-B/-O/-E/-L/-d/-w` grid its unit test checks and on the datasets measured on arm64 (NEON)
(see [Correctness fixes](correctness.md#ungapped-fast-path-record-tie-break-and-z-drop-pr-544)
for that scope).

### Certified CIGAR band for equal-length regions (default, byte-identical)

The global re-alignment in `bwa_gen_cigar3` (`ksw_global2` in a band) runs for each final
region's CIGAR, and also, score only, when two nearby hits are tested for a merge. When the
query and reference spans have equal length, it now first scores the ungapped alignment, which
is itself a global alignment and so bounds the optimum from below. A gapped alignment of two
equal-length sequences has as many inserted as deleted bases, so a path that strays `k` off the
diagonal scores at most `amax*len - (o_ins + o_del) - k*(amax + e_ins + e_del)` (`amax` the
largest matrix entry, which also covers the `--meth` matrices). Every band offset beyond the
largest `k` that can still reach the ungapped score is therefore off every optimal path and
every traceback tie, and `ksw_global2` runs at that certified band when it is narrower than the
usual one, or the ungapped CIGAR is emitted with no DP when it is 0. This applies in every mode,
`--compat` included. Score, CIGAR, `NM` and `MD` are unchanged for every input: regions of
unequal length use the variant below, and any scoring for which the bound does not hold keeps
the usual band (a negative gap open, or `amax + e_ins + e_del <= 0`). Only the `-v 4` debug
trace differs: it prints the band actually used, and nothing for a region the certificate makes
ungapped. On 5M-pair slices (HG00096 WGS and HG00100 WES, hg38) the band cells of the pass
drop from 22.2G to 10.8G (WGS) and from 9.4G to 2.5G (WES); these counts are deterministic and
do not depend on the host or SIMD tier ([#575](https://github.com/fg-labs/bwa-mem3/pull/575)).

When the certified band is above 0 at equal lengths, the ungapped CIGAR is still emitted with no DP
if the diagonal is certified as the traceback itself (`bwa_cert_band` in `src/cigar_cert.cpp`,
through its file-local `bwa_global_cert_band_m`). A path that leaves the diagonal does so in
excursions, each holding at least one inserted and one deleted run, so it cannot beat the ungapped
score when that score falls short of `amax*len - (o_ins + o_del)` by at most `amax + e_ins + e_del`
(the tie the band bound alone leaves at a band of 1). Otherwise, when the certified band is at most
16 diagonals (`BWA_EXC_MAX_V`), a scan bounds every excursion within it
(`bwa_diag_excursions_cannot_gain`): an off-diagonal pair gains its matrix cell minus the diagonal
cell of its query base, an inserted base costs that diagonal cell plus `e_ins + e_del` (an
excursion deletes as many bases as it inserts), and every gap run opens at `min(o_ins, o_del)` or
more. The scan maximises over a superset of the real excursions, so when none of them ends above 0
no path scores above the ungapped alignment; the DP's best score along the diagonal is then the
diagonal's prefix score, `ksw_global2` prefers M on a tie, and its result is the one M run that is
emitted. Wider bands, unequal lengths and the scorings the bound declines keep the DP, as does a
pair past the tie case whose `min(o_ins, o_del)` or `e_ins + e_del` exceeds 2^20. It applies to the
5-letter and the 7-letter (`--meth-context cpg`) matrices alike, with `amax` covering the CpG
conversion cells. Score, CIGAR, `NM` and `MD` are unchanged for every input; the `-v 4` trace
prints nothing for such a region. The scan has SIMD forms on AVX2 (which the AVX-512BW tier also
runs) and NEON that return the scalar scan's answer ([#1037](https://github.com/fg-labs/bwa-mem3/pull/1037)).

`test/unit/test_global_cert_band.cpp` checks every certified pair against `ksw_global2` and the
scalar reference `ksw_global2_scalar_ref` at bands of 1, a random width and the full length, on
both alphabets and on CpG-labelled references, with floors on how many pairs only the scan
certified; checks short scan-decided pairs against an exhaustive gapped DP, and that each one
certified keeps the diagonal at bands of 1, 3, 5, 9 and the full length; pins a gapped path that
ties the diagonal (certified) and its counterpart one point cheaper per gap open (not) at the
scalar banded path, the int16 wavefront and the full width; and pins the scan's own boundary, a
gapped path one point better than the diagonal (declined, checked at the full width) and an exact
tie (certified). The integration cases observe, from the `-v 4` trace, that `bwa_gen_cigar3` and
`bwa_gen_cigar4` (m = 7) skip the DP for certified diagonals.
`test/unit/test_diag_excursions_vec.cpp` checks the SIMD forms against the scalar scan over random
and adversarial inputs, at lengths from 1 to 3000 and bands from 1 to 16, with a control that drops
one diagonal from the lanes and must be caught.

Whole-aligner check, SAM records (`@PG` aside) against the build without the certificate, clang
19.1.7, `-t 16`, hg38 index: md5-identical on 5M-pair slices of HG00096 WGS (2x150 bp:
paired-end, single-end on read 1, and paired-end under `--compat=bwa-mem2`) and of a Twist EM-seq
library under `--meth`, on AMD EPYC 7R13 (Zen 3, AVX2), AMD EPYC 9R14 (Zen 4, AVX-512BW), Intel
Xeon Platinum 8488C (Sapphire Rapids, AVX-512BW) and AWS Graviton4 (NEON). On Apple silicon
(NEON, Apple clang 21) the same held on chr21 for 200k simulated 2x150 bp pairs (paired-end at
`-t 8` and `-t 1`, single-end, `--compat=bwa-mem2`, `-a`, and `-A 2 -B 2 -O 3 -E 2`) and 1M real
WGS pairs (paired and single-end).

### Certified CIGAR band for unequal-length regions (default, byte-identical)

The same certificate covers regions whose query and reference spans differ in length by
`d = tlen - qlen`. The lower bound is the best alignment with a single gap of `|d|` bases (a
deletion when the reference is longer, an insertion when the query is): the diagonal before the
gap, the end diagonal after it, the gap position chosen in one pass. Every global alignment has
`max(0, -d) + t` inserted and `max(0, d) + t` deleted bases for some `t >= 0`, so a path that
strays `x` beyond the corridor between the two diagonals has `t >= x`, both gap kinds, and scores
at most `amax*L - (o_ins + o_del) - e_ins*max(0,-d) - e_del*max(0,d) - t*(amax + e_ins + e_del)`
(`L` the shorter length). The band is therefore certified at `|d|` plus the largest excursion
that can still reach the lower bound, with the same argument for every traceback tie as above.
`ksw_global2` runs at that band, but never below the usual `|d| + 3` floor (the wavefront kernels'
precondition), when it is narrower than the usual one. Score, CIGAR, `NM` and `MD` are unchanged
for every input; only the `-v 4` debug trace prints the narrower band. On the same 5M-pair slices
the band cells of the unequal-length regions drop 45 % (WGS) and 47 % (WES), and those of the
whole pass 26 % and 14 % on top of the equal-length certificate (cells counted exactly per band
row) ([#580](https://github.com/fg-labs/bwa-mem3/pull/580)).

### Flat chaining index and `BWA3_CHAIN_FLAT_CAP` (default, byte-identical)

Seed chaining finds each seed's closest chain in a per-read sorted array of packed
`(position << 20) | chain index` keys instead of the klib B-tree. The key orders exactly as the
position does. When the flat index cannot reproduce the B-tree's answer, the declining seed
changes nothing and the read is re-chained from its seed log through the unchanged B-tree path:
two chains at the same position (the B-tree's tie order depends on its node layout), a seed
position outside `[0, 2^43)`, or a read that would exceed `BWA3_CHAIN_FLAT_CAP` chains (default
512; `0` sends every read to the B-tree). The packed chain index has 20 bits, so a cap above 2^20
(1048576), including one too large for `strtol`, is clamped to 1048576 with a one-time
`[W::chain-flat]` warning on stderr; a malformed or negative value is reported on stderr and the
default used (`chain_flat_parse_cap`).

The output is the same at every cap by construction, clamped or not, because a read that reaches
the cap takes the B-tree replay. `test/regression/chain_flat_replay_identity.sh` checks this on
its generated 300 kb fixture at caps 0, 1, 3, 1048576 (the ceiling, unclamped) and 2000000
(clamped, with the warning). At the default
cap, SAM output was md5-identical to the base on a 5M-pair WGS slice (HG00096, hg38) on
Graviton4 (NEON) and Zen 4 (AVX-512BW, and AVX2 forced), clang 19.1.7, in the default mode and
with `--compat=bwa-mem2` and `--compat=bwa-mem`
([#642](https://github.com/fg-labs/bwa-mem3/pull/642)).

### Third-pass seeding from the first SMEM walk (default, byte-identical)

The third seeding pass (bwtSeed) walks each read forward from base 0, and the first SMEM pass
has already taken that walk. With the lockstep bwtSeed driver (the default), the SMEM pass
records where the bwtSeed walk would stop (`BsdFirstWalk`), and the bwtSeed pass emits that
seed and starts the read there. It does this only when the third pass runs (`max_mem_intv > 0`)
and only when the record's `min_len` and `max_intv` match the call's. With
`BWA3_BWTSEED_LOCKSTEP=0` nothing is recorded and the scalar driver emits the same seeds as before.

Every emitted seed has the same `(rid, m, n, k, s)` as the scalar driver's, in the same order.
A seed taken from a record whose SMEM walk ended in the unique-match walk (the text compare, or
the `l`-row steps that find where the walk ends,
[#847](https://github.com/fg-labs/bwa-mem3/pull/847)) can keep a stale `l` (the walk's last
forward-step `l`). So can a seed exactly minSeedLen long that the lockstep walk finds right to
left with k-only backward steps (`BWA3_BWTSEED_BWD_START`,
performance.md, [#839](https://github.com/fg-labs/bwa-mem3/pull/839)): it keeps the `l` of its walk's first base. No stale `l` is used after seeding:
SA lookup uses `k` and `s`; `l` is read after seeding only for a unique-match SA tag (`s` = 1
and the tag bit set, `ls_s1_tagged`: SA resolution writes the tagged coordinate, and
mem_collect_smem's containment pass hands the tag on), and a stale `l`, a row, never has the
tag bit; the per-read sort keys on `(m, n)`, and the opt-in SMEM dedup compares
`(rid, m, n, k, s)`. `test/bwtseed_lockstep_parity_test` checks this field by field on phiX
windows. SAM output (excluding `@PG`) was identical to the base on an arm64 build (NEON tier) and
an x86-64 build at the AVX2 tier, clang 21, with the lockstep and the scalar driver, on a 10.6 Mb
reference (E. coli K-12 MG1655 plus a 6 Mb chr22 slice) with 40,000 151 bp read pairs and 8,000
long reads: SE, PE and long-read runs at default options and
under `-d 70`, `-w 30` and `--compat=bwa-mem2`, and PE runs under `-k 10`, `-k 30`, `-y 1`,
`-y 5` and `--ks-dedup=on`/`off`. It was also identical on a 5M-pair WGS slice (HG00096,
hg38) on Sapphire Rapids (AVX-512BW), Zen 3 (AVX2) and Graviton4 (NEON), clang 19.1.7
([#674](https://github.com/fg-labs/bwa-mem3/pull/674)).
That end-to-end evidence predates the right-to-left start. The start is checked by
`test/bwtseed_lockstep_parity_test` (with it on and off, against the scalar driver and the
reference walk), by the brute-force seeding oracle (`test/unit/test_mem_seed_oracle.cpp`, round 3
and `mem_collect_smem`) and by `test/regression/bwtseed_lockstep_driver_identity.sh` (whole chr22
runs with the start at the host's setting and pinned to the other one).

## What differs

### Additive SAM tags

The most pervasive difference is two **additive** auxiliary tags that bwa-mem3 emits and upstream does not:

- `MQ:i` — mate mapping quality, present on ~100% of bwa-mem3 records and absent from upstream output.
- `HN:i` — total hit count per primary, present on 54,188 of the 64,763 bwa-mem3 records and on 0 upstream records.

A representative record (`SRR34589119.1`) makes the shape of the difference concrete. bwa-mem3 emits:

```text
… MC:Z:53S12M1D6M2D22M58S  MQ:i:19  AS:i:25  XS:i:23  HN:i:9
```

while upstream emits:

```text
… MC:Z:53S12M1D6M2D22M58S  AS:i:25  XS:i:23
```

Same alignment, same scores — two extra tags. Because these tags are inserted into the optional-field area of the record, the line is no longer byte-identical to upstream even though the alignment it describes is. `MQ:i` is one of the lh3/bwa tags ported in [#35](https://github.com/fg-labs/bwa-mem3/pull/35); `HN:i` is added in [#42](https://github.com/fg-labs/bwa-mem3/pull/42). See [Features → `HN:i` hit count tag](features.md) for the full semantics.

Separately, the `@PG` header line reports `ID:bwa-mem3` / `PN:bwa-mem3` rather than `bwa-mem2`, which is also a byte-level header difference by design. It is not the only one: bwa-mem3 emits a default `@HD` line, which bwa-mem2 v2.2.1 has no code to write at all, so the header block differs by more than `@PG` alone ([#288](https://github.com/fg-labs/bwa-mem3/issues/288)). None of the record-level byte-identity results above depend on the header — every one of them compares alignment records only.

### `pa:f:` renders identically in SAM text and BAM (resolved 2026-08-05)

`pa:f:` is not additive — bwa and bwa-mem2 both emit it — but bwa-mem3 has three
writers where they have one, and the three disagreed with each other until
[#366](https://github.com/fg-labs/bwa-mem3/pull/366)
([#365](https://github.com/fg-labs/bwa-mem3/issues/365)):

| writer | value | guard | position |
| --- | --- | --- | --- |
| `mem_aln2sam` (SAM text) | `"%.3f"`, as both upstreams | non-secondary only | after `SA:Z` |
| `mem_aln_to_bam` (`--bam`) | raw unrounded `float` quotient | none | before `SA:Z` |
| `meth_mem_aln_to_bam` (`--meth`) | raw unrounded `float` quotient | none | before `SA:Z` |

So `bwa-mem3 mem --bam` stored `0.806723` where `bwa-mem3 mem \| samtools view -b`
stored `float32("0.807")`, and under `--compat` the BAM path matched neither
upstream. All three now render through one shared definition, so `--bam` is a
container choice for this tag rather than a content change: the stored float32 is
by construction the one the three-decimal SAM token parses to.

**This is an intentional change to `--bam` and `--meth --bam` output.** A consumer
that read `pa` from a pre-0.8.1 `--bam` file sees a different (correctly rounded)
value, no `pa` on secondary records, and `pa` after `SA:Z` instead of before it.
SAM-text output is unchanged.

Verification scope: `test/regression/alt_pa_parity.sh` (canonical CI configuration — Linux
x86_64, AVX2, mimalloc) generates an ALT-aware fixture whose reads come from the
ALT contig and asserts the decoded float32 is equal record-for-record across the
two containers, at 3,904 records of which 1,904 carry the tag. It fails on the
merge base with 1,356 of those 1,904 differing. Rounding semantics and tag order
are pinned separately in `test/unit/test_bam_pa_tag_parity.cpp`. Nothing here is a
cross-aligner measurement: bwa-mem2 is not run, because the SAM rendering that
both upstreams produce is what the BAM path is being held to.

### Additional supplementary alignments (resolved)

Earlier releases emitted a small number of **additional supplementary (chimeric/split) alignments** that upstream `bwa-mem2` v2.2.1 did not (e.g. on `wes-5M`, 5,123 vs 5,118). This was the previously-unattributed [#127](https://github.com/fg-labs/bwa-mem3/issues/127) finding; it has since been root-caused to the [#123](https://github.com/fg-labs/bwa-mem3/pull/123) total-order dedup sort and **largely reduced by [#257](https://github.com/fg-labs/bwa-mem3/pull/257)**, which cut the extra split alignments from +239 to **+4** on the 5 M WGS cell by restoring bwa-mem2's dedup outcome on the default path. The primary alignment of every affected pair was unchanged throughout; only an extra supplementary record was ever added.

**That +4 is now measured at +0 on a `#268`-carrying build.** Re-measured 2026-07-24 against
bwa-mem2 v2.2.1 on `e722ed0`, comparing the *complete* record stream (all 11 mandatory fields and
every optional tag, byte-for-byte) with only the additive `MQ:i`/`HN:i` removed:

| cell | records | supplementary (bwa-mem2 / bwa-mem3) | result |
|---|---|---|---|
| `wgs-5M` | 10,030,558 | 49,686 / 49,686 | byte-identical |
| `wes-5M` | 10,056,288 | 5,118 / **5,118** | byte-identical |
| `hic-1M` | 2,381,418 | 381,418 / 381,418 | byte-identical |

`hic-1M` is the strongest of the three for this question — it is the cell chosen in
`config/samples.yaml` precisely because chimeric Hi-C ligation products generate heavy
supplementary load, and it shows zero disagreement across 381,418 supplementary records. The
earlier `wes-5M` figure of 5,123 vs 5,118 no longer reproduces; both are 5,118.

Two independent corroborations landed with it. **Cross-architecture:** bwa-mem3 `c6a` (AVX2) and
`c8g` (NEON) are byte-identical on all three cells with *nothing* stripped — `MQ`/`HN` included.
**A third aligner:** `bwa` v0.7.19 was run on `hic-1M` and `wes-5M` (`c6a`, `-t 16`, matching
`mem_flags`) and agrees with both bwa-mem2 and bwa-mem3 over 12.4 M records. That agreement is
byte-identical only *after* the same normalization applied above — alignment records only, since
the `@PG` line names a different program in each of the three outputs, and with the additive
`MQ:i`/`HN:i` stripped from the bwa-mem3 side. The raw SAM streams are **not** byte-identical;
the normalized records are, so the agreement is not an artifact of the shared bwa-mem2 lineage.

`FG-SUPP-ADDITIONS` can be marked resolved for these cells. Scope: three cells on x86, plus the
cross-arch check; it is not a genome-wide guarantee.

**One cross-architecture exception, tracked separately.** On `panel-twist-5M`, `c6a` and `c8g`
differ on exactly **1 of 8,100,270 records** — a phantom `XS` from unzeroed query padding in the
8-bit `kswv` mate-rescue kernels on NEON and AVX-512BW, root-caused in
[#290](https://github.com/fg-labs/bwa-mem3/pull/290), where the fix is still open — so 0.7.1
still carries it. Those two kernels are the entire divergent
set: the AVX2 8-bit kernel and all three 16-bit kernels kept the correct per-cell padding test,
and the SSE tiers have no batched `kswv` kernel at all (mate rescue there runs the scalar
`ksw_align2` path). The split therefore falls between AVX2 and AVX-512BW/NEON, not between x86
and ARM.

(These additions were never a product of the opt-in `--supp-rep-hard-cap` rescoring, which only lowers MAPQ and never adds records.) The `--fast` profile, which keeps the [#123](https://github.com/fg-labs/bwa-mem3/pull/123) sort, still emits them by design.

### Divergences that are latent, opt-in, or per-architecture

The following changes can move alignments, scores, or MAPQ relative to upstream, but did **not** surface as primary-alignment differences on the measured cells because they are gated, latent, or only active on other inputs or architectures:

- **Proper-pair `FLAG` derivation ([#17](https://github.com/fg-labs/bwa-mem3/pull/17), now opt-in via `--proper-pair-from-emitted`).** bwa and bwa-mem2 both derive the `0x2` bit from the top-scoring region `a[0]` even when the record they emit is `a[which]`; `#17` switched bwa-mem3 to `a[which]` so the bit describes the record it rides on. The two differ only when the top region scores below `opt->T` and the first ALT region clears it — which requires the read to have ALT hits, so **without a `.alt` sidecar the branch is structurally unreachable**, not merely rare. This page previously called that latent; it is not. ALT-awareness makes the branch reachable, and on the one cell measured here it did fire: **3,013 of 10,134,006 records** on a 5 M-pair WGS slice (HG00096, GRCh38 with the standard `.alt`), measured on an AWS c6a.4xlarge host (AMD EPYC Milan, x86_64, AVX2 tier), all on decoy (2,377) and ALT/HLA (636) contigs, **none on the primary assembly**. Read that count as this input's, not as a rate: a `.alt` sidecar is what makes the branch reachable, not what guarantees some read reaches it, so another ALT-aware run can move a different number of records or none at all. Because `0x2` is aligner-defined and this made the default path differ from *both* upstreams at once, `#17`'s behavior moved behind `--proper-pair-from-emitted` and the default now matches bwa and bwa-mem2 ([#362](https://github.com/fg-labs/bwa-mem3/issues/362)). The option is a deliberate deviation from both upstreams, so it is **incompatible with `--compat`**: supplying both is a hard error rather than a silently ignored flag — overridable with `--compat-allow-divergent` (unlike `--fast`, which remains a hard error). See [Correctness fixes → Proper-pair flag](correctness.md) and [Features → `--proper-pair-from-emitted`](features.md).
- **SIMD scoring-kernel fixes ([#21](https://github.com/fg-labs/bwa-mem3/pull/21), [#26](https://github.com/fg-labs/bwa-mem3/pull/26), [#28](https://github.com/fg-labs/bwa-mem3/pull/28), [#29](https://github.com/fg-labs/bwa-mem3/pull/29), [#30](https://github.com/fg-labs/bwa-mem3/pull/30), [#31](https://github.com/fg-labs/bwa-mem3/pull/31)).** These correct the batched mate-rescue `kswv` kernels so the suboptimal score (`score2` → `XS:i`/`MAPQ`) converges toward the scalar `ksw_align2` reference. They move `XS`/`MAPQ` on the minority of reads where the SIMD kernel previously diverged, and the affected reads differ by architecture (AVX2 vs NEON vs AVX-512BW). See [Correctness fixes → kswv score2 plateau series](correctness.md).
- **Mate-rescue scoring when the largest substitution score is not the match score, or is not positive ([#633](https://github.com/fg-labs/bwa-mem3/pull/633)).** Two changes, both reachable only on scorings outside the default family: a negative mismatch penalty (`-B` below 0, where a mismatch scores above the match score), a zero match score (`-A 0` with a positive `-B`, where the largest matrix entry is 0), or a match score that wraps the kernels' `int8_t` storage (`-A` 128 or more). Since [#634](https://github.com/fg-labs/bwa-mem3/pull/634) the command line refuses all three (`-A` must be in 1..127 and the effective `-B` in 0..128), so for every scoring it accepts these changes are byte-identical (see below) and only harden the kernels and the 8-bit admission against a scoring set some other way. First, the 8-bit mate-rescue admission (`matesw_use_u8`) and the 8-bit kernels' saturation guard now bound the score by the largest entry of the substitution matrix (folding in the `--meth` matrices for the admission) rather than by the match score. With `-B -4` a mismatch scores +4, so a 200-base mate can reach 800; it used to be admitted to the 8-bit tier and saturate there, and now takes the 16-bit tier, which can change that mate's rescue score, ends and `XS:i`/`MAPQ`. Second, every batched `kswv` kernel (NEON, AVX2 and AVX-512BW, 8- and 16-bit) now reports no second-best (`score2 = te2 = -1`) when that maximum is 0 or less, where the `score2` window used to divide by it (SIGFPE on x86, undefined on NEON; the AVX-512BW 16-bit kernel divided on every batch, so `-A 128` on paired-end input crashed at that tier only), and on a batch with no live lane, where five of the six kernels used to return without writing `score2`/`te2`. With a positive match score and a non-negative mismatch penalty the output is **byte-identical by construction**: the largest matrix entry is then the match score, so the admission is unchanged, and a dead batch is either unreachable (8-bit, under that admission) or has no lane whose `score2` the rescue reads (16-bit, where every lane scored at most 0, below `min_seed_len`). The kernels' handling of these scorings is unit-tested directly (`test/unit/test_kswv_zero_qmax.cpp`), on whichever tier the host selects.
- **Extension results independent of SIMD grouping ([#565](https://github.com/fg-labs/bwa-mem3/pull/565), all targets including both `--compat` targets).** The banded extension kernels used to let a pair's `gscore`/`gtle` depend on the other pairs in its SIMD lane group: when another lane widened the group's column range, a lane's seed-row cells right of its band were zeroed before it could re-read one, and a gap value was stored at the column just past its band. bwa-mem2 v2.2.1 has the same coupling in both kernel widths. Each lane now returns its scalar (`ksw_extend2`) result whatever it is batched with (except `gscore`/`gtle` on lanes every caller clips, in the 8-bit lane-compaction drivers: see the next entry). It is reachable only on highly divergent pairs whose band regrows next to a wider pair. No record changed on the cells measured for it: 5 M-pair WGS (HG00096) and WES (HG00100) slices against hg38, `-t 16 -K 160000000`, on Graviton 4 (NEON) and AMD EPYC 9R45 (AVX-512BW, and AVX2 forced on WGS), clang 19, with the default options and under both `--compat` targets, all md5-identical to the previous build. See [Correctness fixes → Banded-SW extension results depended on their SIMD lane group](correctness.md#banded-sw-extension-results-depended-on-their-simd-lane-group-pr-565).
- **8-bit extension `gscore`/`gtle` on lanes every caller clips (exact lane stop, [#862](https://github.com/fg-labs/bwa-mem3/pull/862), all targets including both `--compat` targets; no record changes).** The 8-bit lane-compaction drivers (NEON, AVX2, AVX-512BW) also stop a lane once its final `gscore` is bound to be at most `score - end_bonus` (`-L`; only for an end bonus of at most 255, as no 8-bit score minus a larger one is nonnegative): every extension caller then clips the end and reads neither `gscore` nor `gtle` (they read them only when `gscore > score - pen_clip`, with the kernel object's end bonus as `pen_clip`, or the smaller of the two directions'), so the kernel may return them as they stood at the stop. Such a lane's kernel `gscore`/`gtle` can then differ from `ksw_extend2`, from the pair scored alone, and between batch compositions and tiers (NEON also applies this arm on other rows than the x86 drivers). `score`, `qle`, `tle` and `max_off` are unchanged, and so is every SAM record; `BWA3_BSW_EXACT_STOP=0` restores the kernel fields too. The kernel tests compare 8-bit results the way the callers read them (`same_for_caller` in `test/framework/ext_result.h`).
- **8-bit banded-SW z-drop gates at huge gap extends ([#579](https://github.com/fg-labs/bwa-mem3/pull/579)).** With an explicit `-E` above 493447, the 8-bit extension kernels' `int32` z-drop term `|drift| * e` can wrap. The Apple-silicon epilogue gate and the AVX2 / AVX-512BW epilogue skips (and their compaction drivers) skipped the z-drop test on rows where the wrapped test could still fire, so those builds could report longer extensions than the ungated kernels on other targets. They now run the test on every row at such extends, as the lean NEON row does. Default scoring is byte-identical by construction. See [Correctness fixes](correctness.md).
- **`-p` cuts a batch only between templates ([#971](https://github.com/fg-labs/bwa-mem3/pull/971), all targets including both `--compat` targets).** bwa and bwa-mem2 cut a `-p` batch at an even record count, which splits a pair at every batch boundary after an odd number of unpaired reads ([lh3/bwa#403](https://github.com/lh3/bwa/issues/403)); bwa-mem3 ends a batch after the first whole template (a pair, or a read with no mate next to it) that brings it to the batch size, so no pair is split at any `-K`. Only interleaved input with both pairs and unpaired reads changes; with only pairs the cuts fall on the same reads. What changes there, including the effect of the moved cuts on the insert-size estimate, is in [Correctness fixes](correctness.md#-p-split-a-pair-at-a-batch-boundary-after-an-unpaired-read-pr-971).
- **Default tie-breaks on mixed `-p` input count templates ([#1058](https://github.com/fg-labs/bwa-mem3/pull/1058), default output only; neither `--compat` target changes).** On `-p` input that holds both pairs and unpaired reads, bwa and bwa-mem2 number each batch's single reads before its pairs, so the seed of an equal-score choice depends on where batches are cut. bwa-mem3 seeds it with the template's position in the input (a pair or a single read counts one), which no `-K` can move. `--compat` keeps the upstream numbering, so it still matches wherever the batches do. Input with only pairs or only single reads has the same seeds either way. See [Correctness fixes](correctness.md#smartpe-template-ids).
- **x86 mate-rescue score of a `-` query base independent of SIMD grouping ([#636](https://github.com/fg-labs/bwa-mem3/pull/636), all targets including both `--compat` targets).** A FASTQ `-` reaches the mate-rescue kernels as code 5 in a forward-oriented mate, and the AVX2 and AVX-512BW 8-bit kernels used 5 as their query pad too. Since they test for the pad only from the first column any lane of the group pads at ([#324](https://github.com/fg-labs/bwa-mem3/pull/324)), a `-` was table-scored or scored as pad depending on the other rescue jobs in its lane group, so its record could change with input order, batch boundaries, `-t` without `-K`, and the x86 tier; the AVX-512BW 16-bit table also scored a `-` as 0 where the other tiers score `w_ambig`. The x86 kernels now use a pad code no query byte can take, so a `-` scores as it already did on NEON, whatever it is batched with. The changed path is limited to x86 forward-oriented rescued mates containing `-`; for every other input the `kswv` results are byte-identical by construction. Once [#639](https://github.com/fg-labs/bwa-mem3/pull/639) reads a `-` as `N` everywhere, no query byte reaches these kernels as 5 and this entry changes no output: it stays as hardening. bwa-mem2 v2.2.1 tests for the pad on every column and so always scores a `-` as pad on x86, which bwa-mem3 did not reproduce before either. See [Correctness fixes](correctness.md).
- **A read base `-` is scored as `N` ([#639](https://github.com/fg-labs/bwa-mem3/pull/639), all targets including both `--compat` targets).** bwa and bwa-mem2 encode a read `-` as a code `5` that no scoring-matrix row defines, so the scalar paths read the next matrix row (`-B` against `A/C/G`, `-1` against `T`, past the matrix against `N`), the vector kernels scored it by tier and width (`w_ambig` or `w_mismatch`), bwa-mem2's x86 8-bit mate rescue scored it as query padding, and both print a NUL byte in SEQ. bwa-mem3 encodes it as `N` (`4`) everywhere, so it is scored and printed as `N` at every tier. Only reads containing a `-` change directly, and input with no `-` is byte-identical; in paired-end input, other pairs in the same batch can change only indirectly, through the batch's insert-size estimate (`mem_pestat`, fixed by `-I`). Sequencer FASTQ does not contain a `-`, and no record with a `-` was byte-identical to either upstream before (bwa-mem3 already printed `N` in SEQ). See [Correctness → A read base `-` is scored as `N`](correctness.md#a-read-base---is-scored-as-n-pr-639).
- **`--meth` pairing of a negative-score end on aarch64 ([#659](https://github.com/fg-labs/bwa-mem3/pull/659), `--meth` only).** Under `--meth` a region can score below zero, and `mem_pair` read its packed score back zero-extended, so the pair score's `int` conversion overflowed: x86 builds never paired such a candidate, while aarch64 builds paired it at `MAPQ` 191/209 with no `AS`. All targets now score it as x86 did. bwa and bwa-mem2 have no `--meth`, and without it no region scores below zero, so this changes no record that either upstream could emit; x86 `--meth` output is byte-identical. See [Correctness → `--meth` pair with a negative-score end on aarch64](correctness.md#--meth-pair-with-a-negative-score-end-on-aarch64-pr-659). Separately, [#743](https://github.com/fg-labs/bwa-mem3/pull/743) defines the finite nonnegative pair-score boundary: scores above `INT32_MAX` now saturate at that limit before integer conversion; the unpaired alternative and MAPQ margins use wide arithmetic. This defines previously undefined high-score behavior, in both ordinary and `--meth` pairing, rather than claiming equivalence at that boundary. Because the pair score saturates while the unpaired alternative stays wide, saturation can conservatively lose proper-pair status: two ends scoring 1.1 billion each at the mean insert size with the default unpaired penalty are preferred unpaired. This policy does not preserve unbounded pair ordering at the overflow boundary. The shared single-end MAPQ calculation also widens the length-times-match product and bounds its default-model integer conversion; multiplicity corrections still precede final clipping. Paired tandem-repeat MAPQ caps are floored at zero when a competitor score exceeds the selected alignment's score, matching the single-end path instead of emitting a negative MAPQ. Other in-range pair-score/MAPQ rounding and negative/non-finite candidate handling are unchanged.
- **`-B 128` mismatch on arm64 ([#986](https://github.com/fg-labs/bwa-mem3/pull/986), all targets including both `--compat` targets).** `-B` accepts an effective mismatch penalty up to 128, stored as -128 in the `int8` substitution matrix. The 128-bit 8-bit extension kernel scored a -128 mismatch as 0 (its bonus/penalty split wrapped in a signed byte, and the NEON diagonal kept that result on purpose), so at an effective `-B 128` (an explicit `-B 128`, or `-A` scaling that reaches it) arm64 output differed from x86 and from bwa and bwa-mem2. It now subtracts the full 128, as the scalar and 16-bit kernels, the AVX2 and AVX-512BW 8-bit kernels and bwa do. Only arm64 output changes: on x86 `mem` runs only the AVX2 or AVX-512BW tier, and the sse41/sse42/avx tiers that share the 128-bit kernel are below that floor. The old and new splits agree on every other score, so `-B 127` and below, the default included, are byte-identical by construction. See [Correctness → `-B 128` scored a mismatch as 0](correctness.md#bsw8-mismatch-128).
- **An empty read's SEQ is written `*` ([#1008](https://github.com/fg-labs/bwa-mem3/pull/1008), all targets including both `--compat` targets).** bwa and bwa-mem2 write a read with no bases (as trimmers leave) with an empty SEQ column in SAM text, which SAM does not allow: htsjdk's strict SAM reader, Picard's default, rejects the record (`Empty field at position 9`), while htslib reads it as `*`. bwa-mem3 writes `*`, as its `--bam` output already stored it; QUAL was already `*`. Only the SEQ column of zero-length reads changes (an unmapped read, or the empty end of a pair, whose FLAG and mate fields are unchanged); every read with bases is byte-identical by construction, and `--bam` output is unchanged. See [Correctness → An empty read was written with an empty SEQ column](correctness.md#empty-read-seq).
- **Last `.alt` name with no final newline ([#1009](https://github.com/fg-labs/bwa-mem3/pull/1009), all targets including both `--compat` targets).** bwa and bwa-mem2 look a `.alt` name up only when they reach a tab or a line end, so a `.alt` file of bare names whose last line has no final newline loses that name and its contig is not ALT. bwa-mem3 flags it, so its hits are treated as ALT hits in primary selection and MAPQ (unless `-j`) and a generated `@SQ` line carries `AH:*`. Only a `.alt` with no SAM record before its last line, and no final newline, changes: in a SAM-format `.alt` such as GRCh38's a tab ends every name, and a last line with no tab after earlier SAM records is read as a record cut off inside its QNAME, which flags nothing and warns. A SAM `.alt` cut off inside its first QNAME has no earlier record and is read as bare names, so its last line can flag a contig. `--alt-project` is unaffected, since it refuses a `.alt` with no SAM record. See [Methylation ALT projection](#methylation-alt-projection) and [Correctness → Last `.alt` name with no final newline](correctness.md#alt-last-name-eof).
- **Scalar local SW exact at an insertion gap open of 0 ([#886](https://github.com/fg-labs/bwa-mem3/pull/886), all targets including both `--compat` targets).** The striped `ksw_u8`/`ksw_i16` kernels behind `ksw_align2` stopped their lazy-F loop too early at `-O x,0` and could under-score an insertion that crosses a stripe boundary; bwa and bwa-mem2 have the same kernels. bwa-mem3 now scores those alignments exactly, as its kswv rescue already did. When insertion gap costs fit the kernel's unsigned lane, only `-O x,0` can change: the `--meth` scalar mate rescue and conversion-blind reprice, mate rescue on a window longer than kswv can hold (see the #810 entry below), and the short-seed screen, which at the default `-W` runs only on reads longer than 724 bp. Positive insertion opens are byte-identical by construction when `o_ins + e_ins` is below 256 on the 8-bit kernel or 65536 on the 16-bit one; larger gap costs wrap, and their output can change too. This fix does not correct that pre-existing wrapping. Those are the paths #886 changed relative to earlier bwa-mem3; relative to upstream, bwa-mem3's mate rescue at `-O x,0` differs on every rescue path, kswv included (next entry).
- **Mate rescue at an insertion gap open of 0 ([#886](https://github.com/fg-labs/bwa-mem3/pull/886), [#987](https://github.com/fg-labs/bwa-mem3/pull/987), all targets including both `--compat` targets).** bwa 0.7.19 runs mate rescue through the striped `ksw_align2`, which at `-O x,0` under-scores an insertion that continues at least two query bases past a stripe boundary (the defect #886 fixed in bwa-mem3's copy), and so do bwa-mem2 v2.2.1's builds below AVX-512BW; its AVX-512BW build rescues with batched kswv kernels instead. While both gaps' costs fit the kernel lanes (each open-plus-extend sum below 256 on the 8-bit kernel, 65536 on the 16-bit one; at `-O x,0` the insertion sum is `e_ins`), bwa-mem3 scores those alignments exactly on every rescue path while the rescue score stays within 32767: the batched kswv kernels always did where they run, and the scalar path does since #886. A long mate at a large `-A` (6,554 bases or more at `-A 5`) can pass 32767; its job runs `ksw_align2`, which saturates there as bwa's does (see [Correctness → #890](correctness.md#mate-rescue-i16-saturation)). Past those sums `ksw_align2`'s own gap constants wrap, so its score is not exact (see [Correctness → #897](correctness.md#mate-rescue-gap-costs)). This is an upstream bug, so bwa-mem3 keeps the exact score in every mode and documents the divergence instead of reproducing it or warning: under `-O x,0`, `--compat` output can differ from its target, through a rescued mate's mapping, position, CIGAR, `AS`/`XS` or `MAPQ` and its mate's record. A positive insertion open is unaffected while `o_ins + e_ins` stays below 256 on the 8-bit kernel (65536 on the 16-bit one), the default included. The scope and the measurement are under [Where `--compat` output differs from its target](#compat-exceptions).
- **Seeding correctness fixes ([#55](https://github.com/fg-labs/bwa-mem3/pull/55), [#73](https://github.com/fg-labs/bwa-mem3/pull/73), [#100](https://github.com/fg-labs/bwa-mem3/pull/100)).** These fix buffer sizing and a prefetch-mask precedence bug. They change alignments only where the old bug actually triggered (e.g. reads longer than 151 bp for [#55](https://github.com/fg-labs/bwa-mem3/pull/55); [#73](https://github.com/fg-labs/bwa-mem3/pull/73) is a prefetch hint with no semantic change).
- **Opt-in MAPQ rescoring ([#56](https://github.com/fg-labs/bwa-mem3/pull/56), [#101](https://github.com/fg-labs/bwa-mem3/pull/101), [#118](https://github.com/fg-labs/bwa-mem3/pull/118), default-off).** `--supp-rep-hard-cap INT` forces MAPQ=0 on supplementary alignments anchored in repetitive seeds. With no flag the output is unchanged; [#101](https://github.com/fg-labs/bwa-mem3/pull/101) makes the flag actually take effect (it shipped as a silent no-op before), and [#118](https://github.com/fg-labs/bwa-mem3/pull/118) is its regression test. See [Features → `--supp-rep-hard-cap`](features.md).
- **Input-order-independent tie-breaks ([#767](https://github.com/fg-labs/bwa-mem3/pull/767), opt-in via `--tie-break name`, default-off).** bwa and bwa-mem2 seed the equal-score tie-breaks (which equal-score region is primary, which equally good pairing is emitted) from the read's position in the input; the default `--tie-break index` does the same and is byte-identical, except on `-p` input that mixes pairs and single reads ([#1058](correctness.md#smartpe-template-ids)). `--tie-break name` seeds them from a hash of the read name, so the choice no longer depends on input order, subsetting or sharding (paired-end also needs `-I`). Scores are unchanged, but on reads and pairs with tied alignments the chosen placement, and with it a mate's `AS`, MAPQ and proper-pair flag, a split read's primary segment and supplementary MAPQ cap, or whether a supplementary is emitted, can differ from upstream's. `--compat` refuses it (`--compat-allow-divergent` overrides).
- **ALT projection ([#775](https://github.com/fg-labs/bwa-mem3/pull/775), opt-in via `--alt-project`, default-off).** Default output is unchanged by construction: with the flag off `opt->alt_lift` is NULL, so `mem_alt_project` is never called, and the per-region `is_alt` stamp it relies on only moves ahead of the paired-end shrink of the region array, which copies regions without reading `is_alt`. With the flag and an ALT-aware index, alignments to ALT contigs are lifted onto the primary assembly through the `.alt` CIGAR before primary marking, pairing and MAPQ, and one hit is kept at each locus. A read can therefore be placed, paired and given a MAPQ that neither upstream would produce. A lifted read is written on the primary assembly with CIGAR, `NM` and `MD` from its alignment there, while `AS` stays the ALT score that placed it (so `AS` can exceed what the CIGAR implies). A dropped lifted hit takes with it what ALT-aware mapping would write for the ALT hit (the `pa:f:` tag, its `XA` entry, and any supplementary ALT record with the `SA:Z` tag pointing to it), and `XA` and `HN` on the remaining record can change. Hits the lift cannot describe stay on the ALT contig under `--alt-project keep-alt`; `--alt-project primary` drops them before primary marking, so no `@SQ` line, RNAME, RNEXT, `SA` or `XA` in its output names an ALT contig (only the provenance tags `XL:Z` and `OA:Z` do), and a read left with no hit is unmapped with `OA:Z`. `--compat` refuses it (`--compat-allow-divergent` overrides). See [CLI → mem `--alt-project`](../cli/mem.md#--alt-project-mode--let-alt-haplotypes-decide-placement) for which hits are lifted and which are kept.
- **Tie-break determinism ([#123](https://github.com/fg-labs/bwa-mem3/pull/123), reverted on the default path in 0.7.1).** `#123`'s strict total order + pdqsort at the dedup-patch sort sites reordered equal-scoring ties relative to bwa-mem2's partial-order outcome. As of 0.7.1 the default path restores bwa-mem2's comparator + introsort outcome ([#257](https://github.com/fg-labs/bwa-mem3/pull/257)) and recovers pdqsort's speed only on tie-free inputs ([#261](https://github.com/fg-labs/bwa-mem3/pull/261)); `#123`'s behavior now lives behind `--fast`, where it remains **not** byte-identical.
- **Score-gated chain-extension cap and its `MAPQ` seed ([#269](https://github.com/fg-labs/bwa-mem3/pull/269), default on under `--fast`).** Two coupled opt-in levers. `--extend-tie-frac` (with `--extend-tie-floor`) extends a chain to banded-SW only when its weight is within a fraction of the best chain's, so a non-competitive tail chain that the default would have scored is **removed before extension** — which can drop a candidate secondary and move `XS`/secondary/`MAPQ`. `--extend-csub` then feeds the weight of a pruned chain back in as a competitor-score estimate so the pruning does not *inflate* `MAPQ`. Each alignment is charged the read's heaviest pruned chain, unless that chain is shown to align to another part of the read, as the other piece of a split read does. A chain's seeds do not show that, because they can cover less of the read than the chain would align to. So where a pruned chain would lower a `MAPQ`, the heaviest ones, at most 20 per read, are extended, for their span only, and each is then charged only to the alignments its span overlaps by the mask level (`-X`, by default 50 % of the shorter of the two), the rule primary marking uses. The heaviest chain that is not extended counts against every alignment, including those that mate rescue adds later. An extension stays within `-w` of the chain's diagonal, so a chain whose alignment has gaps that add up to a larger shift can be taken to cover less of the read than it does. When a read also has a hit that overlaps two others, a chain that should be extended can be missed; it is then charged to every alignment. Releases before [#1084](https://github.com/fg-labs/bwa-mem3/pull/1084) charged the heaviest pruned chain to every alignment of the read, so a split read was charged its own other piece. An alignment that scores no more than the minimum seed length can lose a few `MAPQ` points when it is spared a chain, because the default competitor score, the minimum seed length, then applies. A piece that mate rescue recovers can still be charged the chain pruned for that same piece. This changes emitted `MAPQ` and `XS`, the copies of `MAPQ` in `MQ` and `SA`, and, under `--meth`, `YQ`, on **both** the scalar single-end path (`mem_approx_mapq_se`) and the batched paired-end pairing path (`mem_capped_pair_subo`). All three options (`--extend-tie-frac`, `--extend-tie-floor`, `--extend-csub`) are off by default, and with them off the gate is a no-op: the alignment records are md5-identical to the baseline build — verified over a 197k-pair panel slice (404,199 records) on both the default path and `--fast` with the gate off, `@PG` and the additive `MQ:i`/`HN:i` tags excluded as elsewhere on this page. `--fast` folds them in — in both non-meth and `--meth` mode — at `--extend-tie-frac 0.95 --extend-tie-floor 1` with `--extend-csub` forced on, where the combination is **not** byte-identical by design. On truth-graded simulations (WGS, exome, panel-targets, and methylation) the gate is placement-neutral — worst-case −0.007 pp correct-placement delta vs the uncapped baseline; the movement is `MAPQ` recalibration (`csub`) and low-confidence secondaries, with the `MAPQ`-error-rate measurements taken on an AWS c6a.4xlarge host (AMD EPYC Milan, x86_64, AVX2 tier). The `MAPQ`-error-rate measurements predate the span check: they were taken when the heaviest pruned chain counted against every alignment of the read. The placement figure is unaffected, since the check does not change which chains are kept. Read those figures as scoped to those workloads and that host/tier, not a guarantee across all inputs and architectures. See [Features → `--extend-tie-frac`](features.md) and [modes → `--fast`](modes.md).
- **Mate-concordant chain cap with `-I` on a sliced first batch ([#768](https://github.com/fg-labs/bwa-mem3/pull/768), `--fast` or `--max-extend-chains` with bare `--extend-mate-concordant`, only with `-I`).** The auto mate-concordant window is the proper-pair insert high bound, which `-I` supplies up front. The whole-batch align path published that bound before aligning, but the cohort-sliced path did not, so a first batch read in slices (the default) was capped with the 1000 bp fallback window until the pair step published `-I`'s bound. Releases before this fix could therefore give different records for the same `--fast -I` run with and without slicing (`--cohort-slices 0`). Both paths now publish `-I`'s bound before aligning (`mem_publish_fixed_insert_high`), which removes this source of difference between sliced and unsliced runs; unsliced output is unchanged. Measured on 115,144 human read pairs drawn from segmental-duplication and low-mappability regions, aligned to GRCh38 (no-alt, with decoys) with `--fast -I 413.56,170.91,1230,1` (a 1230 bp insert high bound, which sits above the 1000 bp fallback, so the two windows differ) and default batching (Apple M-series, NEON tier, Apple clang 21): before the fix, slicing changed 377 records; after it, sliced and unsliced output were identical on that data set. Read this as scoped to that data set and host/tier and to the regression fixture below, not as a guarantee that sliced and unsliced output match for every input. Without `-I` the window still uses the fallback until the first successful FR insert-size estimate, as before: a batch with too few unique FR pairs fails its estimate and publishes no bound, so the fallback can persist past the first batch, and a later failed estimate keeps the previous bound. The default path has no chain cap and is unaffected. `test/regression/fixed_insert_slice_identity.sh` checks the sliced and unsliced outputs on a fixture where the window size changes the output. See [`mem` → `--extend-mate-concordant`](../cli/mem.md).
- **Signed-`char` nt4-encoding hardening (`bntseq.cpp`, `bwamem.cpp`; [#456](https://github.com/fg-labs/bwa-mem3/pull/456)).** The nt4 re-encoding of sequence bytes indexed `nst_nt4_table` / compared against the encoded range using a plain `char`. On signed-`char` platforms (x86) a byte `>= 0x80` is negative, so it passed the `< 4`/`< 5` guard and was stored verbatim (and `add1` indexed the 256-entry table at a negative offset — an out-of-bounds read), feeding an out-of-range value to the scoring matrix. Casting the guard operand to `unsigned char` routes such a byte through the table to `N` (code 4). This affects **only** reads or references containing bytes `>= 0x80` (i.e. non-ACGTN, corrupt/adversarial input); all ACGTN and pre-encoded input is unchanged. On unsigned-`char` platforms (ARM) `char` was already unsigned and no byte reached the buggy branch, so there is no change there — the fix makes x86 match the behavior ARM already had, **removing** a per-architecture divergence rather than adding one. Equivalence on valid input here is **by construction, not a measured concordance claim**: the stored value differs from the pre-fix code *only* for input bytes `>= 0x80`, which ACGTN and pre-encoded input never contain, so every real read is unchanged independent of workload, host, architecture, or SIMD tier — there is nothing per-fixture to attribute. This entry therefore asserts **no** SAM byte-identity result, and in particular says nothing about the header block; it is a statement about the *alignment-record* bytes for the reads the re-encoding touches. The signed-`char` bug could fire only on x86; ARM was already correct, so no fixture exercises a change on it.
- **All chains dropped by the weight filter ([#310](https://github.com/fg-labs/bwa-mem3/issues/310), default fixed in [#489](https://github.com/fg-labs/bwa-mem3/pull/489)).** When `-W` or a long-read preset makes the weight filter drop every chain for a read, bwa-mem2 aligns the read from the chain it just rejected, through a count its seqid-range bookkeeping rebuilds for the emptied array; bwa leaves the read unmapped. The default now follows bwa; `--compat=bwa-mem2` reproduces bwa-mem2. Unreachable at default settings, since `min_chain_weight` defaults to 0.
- **Suffix-array sentinel offset in the prefetch lookup ([#469](https://github.com/fg-labs/bwa-mem3/pull/469)).** The software-pipelined SA lookup (`get_sa_entries_prefetch` → `call_one_step`) dropped the accumulated LF-walk offset when the walk reached the sentinel (`$`) row: it set the coordinate to `0` instead of `offset`, so any hit whose SA walk reaches the sentinel before a sampled row was reported up to `offset` bases too far left. This affects only hits within the first few bases of the *concatenated* reference. The straight-line sibling `get_sa_entry_compressed` already returns `offset` here, and so does lh3/bwa's `bwt_sa` (it accounts for the walk even at row 0 — `bwt_invPsi` returns 0 at the primary and `bwt->sa[0] = -1` compensates); bwa-mem2 introduced this drop in its SA rewrite and bwa-mem3 inherited it, so the fix **diverges from bwa-mem2** on those hits while converging bwa-mem3's prefetch path onto both its own scalar accessor and lh3/bwa. `--compat=bwa-mem2` keeps bwa-mem2's dropped offset (`compat_target_t::sa_sentinel_drop_offset`), because reproducing bwa-mem2 v2.2.1's records is that target's contract and this is one of its alignments, exactly as the #310 exception above records bwa-mem2's resurrected chain; the default and `--compat=bwa-mem` report the correct coordinate. Latent on every measured cell (chr22 400 k `-t1`/`-t8`, WGS 2 M, `--meth` 92 k all byte-identical, measured on Apple Silicon — arm64, macOS, NEON tier; the SA lookup is a scalar pointer-walk with no SIMD-tier dependence, so the result is tier-independent) because a real read almost never maps to the first bases of the assembly (hg38 opens with long `N` runs); it is reachable on small or custom references — viral, amplicon, bacterial, and test fixtures — where contig 0 is immediately mappable. A fails-before/passes-after regression sweeps every SA row of a phix index, asserting the prefetch pipeline agrees with `get_sa_entry_compressed` (`test/sa_lookup_sentinel_parity_test.cpp`).
- **Banded-SW `qlen` band-clamp overflow fix ([#468](https://github.com/fg-labs/bwa-mem3/pull/468)).** The batch SW wrappers (`smithWatermanBatchWrapper{8,16}`) pre-scaled the per-lane clamp reach as `len2 * max_sc` into a narrow `uint8_t` (8-bit tiers) / `uint16_t` (16-bit tiers) slot, which wraps once the product exceeds 255 / 65535. `max_sc` is the largest scoring-matrix entry, which for any standard matrix is the match reward `A` — the mismatch and ambiguous entries are stored negative — so the overflow trigger is `len2 * A` crossing the slot ceiling and does **not** depend on `-B`. A wrapped reach makes the vector band **narrower** than `scalarBandedSWA` computes (which uses native `int`), so the extension can miss an off-diagonal optimum the scalar reference finds. The fix carries the reach in a wide `int32_t` slot, matching the scalar band formula exactly; bwa-mem2 inherits the same narrow-slot overflow, so this diverges from bwa-mem2 on the affected reads while converging bwa-mem3's vector tiers onto its own scalar reference. **The reachable case is the 16-bit tier only:** on the 8-bit tier the production routing envelope (`bsw8_envelope_ok`) admits a pair only when `len2 * A` is already below 255 (and only when the seed score `h0 >= 0`: a negative `h0`, which only `--meth` produces, routes to the 16-bit tier when `h0 + min(len1, len2) * A` is non-negative and below the 16-bit length bound, and to the scalar tier otherwise), so the narrow `uint8_t` slot never overflows on a routed pair and the 8-bit widening is **defensive** (no shipped-output change); the divergence is confined to the 16-bit tier with a long query segment at non-default `-A ≥ 3` (`len2 * A > 65535` — e.g. `len2 ≳ 21846 bp` at `-A3`) carrying an off-diagonal indel. (`-A2` cannot reach it: the ref-window length guard caps `len2 ≤ 32767`, so `len2 * 2 ≤ 65534` never overflows the `uint16_t` slot.) Latent on near-diagonal input regardless of tier (a wider band cannot change a near-diagonal optimum), so on normal read lengths the fix is byte-identical. A full-field kernel byte-identity gate — every result field per pair for both the extension (`score`/`tle`/`gtle`/`qle`/`gscore`/`max_off`) and mate-rescue (`score`/`te`/`qe`/`score2`/`te2`/`tb`/`qb`) kernels, 60,009 pairs per cell — recorded **zero** discordant pairs at query/reference lengths 100/150/250: at bwa's default `-A1` (and a 10%-ambiguous-base variant) and at non-default `-A3` on the forced 16-bit tier, with the batch composition held fixed across the A/B (fixed `-K` and `-t`, so both builds route identical lanes); measured on Apple Silicon (M2 Max, arm64, NEON tier). The whole-aligner byte-identity harness is likewise unchanged on chr22 / WGS / `--meth`, and the x86 SSE4.1 / AVX2 / AVX-512BW tiers are built and exercised on every CI run. Every result here is scoped to fixed batching. It moves only reads whose optimum needs a band wider than the wrapped value — reachable only in the 16-bit long-query `-A ≥ 3` case above, which the `test/unit/test_bandedswa_band_clamp.cpp` regression covers directly (it fails on the narrow-slot kernel and passes on the wide-slot fix).
- **Banded-SW 16-bit z-drop gap-extend weighting ([#471](https://github.com/fg-labs/bwa-mem3/pull/471)).** `scalarBandedSWA` gates its z-drop early-exit on `(max - m) - |drift| * e_{del|ins} > zdrop`, weighting the off-diagonal drift by the gap-extend penalty (the `* e_del` / `* e_ins` factors in its `else if (zdrop > 0)` block). The three 16-bit vector kernels (`smithWaterman{256,512,128}_16`, via the `ZSCORE16` macro) computed the direction-appropriate `insdel` penalty but dropped the multiply, testing `(max - m) - |drift|` instead. The 8-bit kernels and the scalar reference both apply the factor (the 8-bit kernels via a wide-int32 z-drop), so only the 16-bit tiers were affected. At the default `-E 1` the factor is 1, so this is a **no-op there and byte-identical**; it diverges only at non-default gap-extend (`-E > 1`) on reads whose optimal alignment goes off-diagonal (an indel) and drops in score near the z-drop horizon, where the under-weighted term z-dropped the vector extension earlier than the scalar — bwa-mem2's 16-bit kernel has the same omission, so the fix diverges from bwa-mem2 on those reads while converging bwa-mem3's 16-bit tier onto its own scalar reference. The fix forms `|drift| * e` in wide `int32` and narrows with a saturating pack, so the product cannot wrap `int16` (on saturation the residual drop is deeply negative and the z-drop cannot fire, which the scalar's native-int arithmetic also yields). Latent on the default-`-E` byte-identity harness: the isolated SW-kernel byte-identity gate compares every result field per aligned pair and recorded **zero discordant pairs** on the NEON 8-bit and 16-bit kernels for both the extension and mate-rescue paths — 60,009 pairs per mode at query/reference lengths 100/150/250, 10% ambiguous bases, and a pair count not divisible by the 16-lane width (so padded lanes are covered) — and the whole-aligner byte-identity check passes on chr22 `-t1`/`-t8` and `--meth`; measured on Apple Silicon (M2 Max, arm64, NEON tier). Default-`-E` extend throughput on the affected 16-bit tier is neutral (isolated-kernel A/B: +1.3% at length 250, inside the run-to-run noise floor bounded by the byte-identical 8-bit tier's own ±0.9–3.3% swing across the same A/B — no regression). The non-default-`-E` correctness is checked by a fails-before/passes-after differential unit test against `scalarBandedSWA` (`test/unit/test_bandedswa_zdrop_gate.cpp`), which runs on every CI SIMD tier (NEON, SSE4.1, AVX2, AVX-512BW), so each tier's kernel is exercised at `-E > 1` against the scalar oracle.
- **Banded-SW 16-bit x86 gap-open unsigned-subtract clamp ([#480](https://github.com/fg-labs/bwa-mem3/pull/480)).** The AVX2 (256-bit) and AVX-512BW (512-bit) 16-bit banded-extension cores (`MAIN_CODE16_CORE`) formed the gap-open term with `subs_epu16(m11, open)` — unsigned-saturating subtraction, correct only while `m11 ≥ 0`. But `m11 = h00 + sbt11` goes **negative** when a positive diagonal `H` meets a mismatch or ambiguous-base (`N`) penalty, and unsigned-saturating subtract then reads that negative value as a large unsigned, so the term stays negative and leaks a sub-zero `E`/`F` into the band's leading/trailing zero-scan. A stray `-1` there shifts `head`/`tail` and corrupts **`gtle`** (the target end coordinate) on a degenerate alignment where every chain is filtered below `h0`. The 128-bit core already used a signed `sub` + `max(., 0)` (an explicit zero floor) and was correct; the fix clamps `m11 ≥ 0` once up front and keeps the cheap `subs_epu16`, matching the scalar oracle's signed-sub-then-floor for one added op. bwa-mem2 inherits the same narrow unsigned-subtract in its 16-bit cores, so the fix **diverges from bwa-mem2** on the affected reads while converging bwa-mem3's wide x86 tiers onto its own scalar reference and 128-bit core. **The reachable case is the x86 16-bit tier only** (the 128-bit/`sse41` and NEON cores were already correct), confined to the degenerate all-chains-filtered case the parity harness surfaces (1 pair in 512 at the harness's input); it is latent — byte-identical — on all non-degenerate input. A kernel-level cross-tier byte-identity gate — emit the golden on the correct 128-bit (`sse41`) tier and check it on the fixed 256-bit (`avx2`) tier — recorded the fixed AVX2 path **byte-identical to the 128-bit path across 60,009 extension pairs** (query/reference lengths 100/150/250, 10% ambiguous bases, and a pair count not divisible by the 16-lane width so padded lanes are covered) on **every** result field, with the pair batch held fixed and identical across the two tiers — the same 60,009 pairs in the same order, so both tiers pack the same lanes and the same padding (the isolated-kernel analog of pinning `-K`, since no aligner batching is involved in a kernel-only gate); measured on an AWS c6a.4xlarge host (AMD EPYC Milan / Zen3, x86_64, AVX2 tier), clang-19, with the unit suite passing (287/287) on that tier. The AVX-512BW 512-bit core carries the **identical source fix** but was not separately hardware byte-identity-validated (the repro host was AVX2-only); it is built and exercised against the scalar oracle on every CI AVX-512BW run by the differential parity case this PR adds (`test/unit/test_bandedswa_asym.cpp`, an all-fields + ambiguous-`N` comparison against `scalarBandedSWA`, with a tier-exposure sentinel so the cross-tier coverage is explicit). This entry asserts a **kernel-level** byte-identity result and a per-architecture correctness convergence; it makes **no** whole-aligner x86 SAM byte-identity claim for this fix, and says nothing about the header block. Throughput is a **separate** isolated-kernel measurement, kept distinct from the byte-identity gate above: run in isolation, the 16-bit extension kernel costs about **−4 to −5%** from the added clamp op — 250 bp query −5.2%, 1000 bp query −4.3% vs the blessed base — measured with a standalone single-kernel throughput benchmark on the same AWS c6a.4xlarge host (AMD EPYC Milan / Zen3, x86_64, AVX2 tier), clang-19. Being a single-kernel figure, it has no aligner thread count or batch size to report; the 8-bit path and short-read alignment are untouched.
- **`--rescue-kmer=16` anchor-table empty marker ([#631](https://github.com/fg-labs/bwa-mem3/pull/631), opt-in only).** At K=16 the anchor scan's empty-slot marker was also the all-T k-mer's code, so an all-T k-mer in the mate or the window could vote with a position left by an earlier read on the same thread, making the rescue narrowing and `--rescue-skip` decisions depend on thread count and batch composition; the marker now lies outside the code space. Output changes only under `--rescue-kmer=16`, on mates or windows containing an all-T 16-mer (under `--meth`, a 16-base C/T run on the OT strand or G/A run on the OB strand); K=1..15, the default (off) and bare `--rescue-kmer` (K=6) are byte-identical.
- **A NUL byte in a read's quality string is written out ([#865](https://github.com/fg-labs/bwa-mem3/pull/865), SAM text output only).** bwa-mem3 writes each SAM text record by its recorded length; bwa and bwa-mem2 write it with `fputs`, which stops at the first NUL byte. The FASTQ reader does not reject a quality byte below `!`, and the record carries the read's QUAL bytes as read, so for a read whose raw QUAL holds a NUL byte, bwa-mem2 drops the rest of that record from the NUL on, its newline included (the next record then continues that line), while bwa-mem3 writes the whole record, the NUL byte included. Both are invalid SAM. Only such records differ: a NUL in SEQ is written as a base code either way, and BAM output and `--meth` output (both written through htslib) are unaffected.
- **A NUL byte in a read's sequence keeps the read whole under `--legacy-reader` ([#1019](https://github.com/fg-labs/bwa-mem3/pull/1019), both readers and both `--compat` targets).** bwa-mem2 v2.2.1's `kseq2bseq1` sets a read's length with `strlen`, so its reader cuts a read at the first NUL byte in SEQ and aligns only the bases before it; bwa 0.7.19's sets it from the parsed length (`s->l_seq = ks->seq.l`) and keeps the read whole. bwa-mem3's default reader already kept the parsed length, and since #1019 `--legacy-reader` does too, under both `--compat` targets, so a read with a NUL byte in SEQ matches bwa 0.7.19 and differs from bwa-mem2 v2.2.1: the read's record, its mate's in paired-end input, and through the batch boundaries and insert-size estimate (fixed with `-I`) possibly other reads'. Without `--meth`, a byte below 4 is taken as an already-encoded base, so a NUL is aligned and written as `A`; with `--meth`, ingest writes every control byte as `N` first, so the read is still whole but the NUL is aligned and written as `N`. `--compat=bwa-mem2` does not reproduce the cut. Input with no NUL byte in SEQ is unaffected.

- **Lazy rescue `score2` at zero insertion gap open ([#868](https://github.com/fg-labs/bwa-mem3/pull/868), lifted by [#887](https://github.com/fg-labs/bwa-mem3/pull/887)).** From #868 until [#887](https://github.com/fg-labs/bwa-mem3/pull/887), non-`--meth` paired-end runs at `-O x,0` kept lazy rescue `score2` off: banded rescue parents computed `score2` eagerly, as with `BWA3_RESCUE_LAZY=0`. The scalar `ksw_align2` forward pass that completes a pending `score2` could then miss stripe-crossing insertions at this scoring; where its best score or endpoint differed from the banded result the lazy cross-check aborted, and where only `score2` differed it could silently change `csub` and hence MAPQ and `XS:i`. The gate avoided both, changing path only at zero insertion gap open. With the kernel defect fixed ([#883](https://github.com/fg-labs/bwa-mem3/issues/883), see the entry above), `ksw_align2` is exact at `-O x,0` too, and [#887](https://github.com/fg-labs/bwa-mem3/pull/887) removed the gate: lazy `score2` runs at `-O x,0` again, byte-identical to eager `score2`, so `-O x,0` output is the same as with the gate. Checked by `rescue_lazy_identity.sh`'s `-O 6,0` leg and, on 1M HG00096 WGS pairs against hg38 at `-O 6,0 -E 1,6` (1,781,734 `score2` values left pending), lazy output byte-identical to `BWA3_RESCUE_LAZY=0` and to the gated build (Apple silicon, NEON, clang 21). Default scoring is unchanged.

- **Mate rescue on windows longer than 32767 rows ([#810](https://github.com/fg-labs/bwa-mem3/issues/810), [#885](https://github.com/fg-labs/bwa-mem3/pull/885), all targets including both `--compat` targets).** The batched rescue kernels took a lane group's row count, its longest window, as a signed 16-bit integer, so a group holding a window longer than 32767 rows ran a negative row count (no rows) or a truncated one (no hits past it), and the group's rescues came back empty or short; and each job's `score2` exclusion zone was kept in 16 bits, so on a window of at most 32767 rows whose best hit ended near row 32767 a hit inside the zone could be reported as `score2` (`XS:i`, `MAPQ`). The kernels now take a 32-bit row count, read the best row as unsigned and keep the zone in 32 bits, so a window of up to 65535 rows runs on them exactly. A window whose row count plus the mate's length exceeds 32768 runs on them only where that gives `ksw_align2`'s result whatever else is staged (insertion and deletion costs that fit the selected byte or word gap representation, a mate whose 16-bit score cannot saturate, no `--rescue-kmer` narrowing; at any insertion gap open, 0 included since [#896](https://github.com/fg-labs/bwa-mem3/issues/896) (PR [#898](https://github.com/fg-labs/bwa-mem3/pull/898))) and, past 32767 rows, while the rescue round's staging budget (`BWA3_RESCUE_LONG_STAGE_MB`) has room; any other such window, a window longer than 65535 rows and a mate of more than 32,752 bases run the scalar `ksw_align2` over the whole window, as bwa does (bwa-mem2 v2.2.1 does too except on AVX-512BW, where it uses the same kernel). The route preserves the scalar result. At an insertion gap open of 0 (`-O x,0`) those windows kept the scalar route until #896 sent them to the kernels too, with the same output: the scalar scores there are exact since #886 and can be higher than bwa's, since `ksw_align2` no longer misses an insertion that crosses a stripe (see the #886 entry above), and the kernels give the same result. Output changes only where a rescue window is that long, that is when the proper-pair insert-size range plus twice the read length passes 32768 (a range of about 32.5 kb for 2x150 reads, less for longer reads), and there it matches bwa 0.7.17 (`--compat=bwa-mem2`) and bwa 0.7.19 (`--compat=bwa-mem`) and no longer depends on `-t`. Measured on the reporter's 775,000-pair interleaved file (hg19, RF proper-pair bound 34 kb), clang 19, on Apple M1 Max (NEON) at `-t 10` and staging budgets 0, 64 and the default; an earlier form of this change, with the same kernels and the same routing on that file, also matched bwa 0.7.17 there at `-t 1`, `-t 4` and `-t 10` on AMD EPYC 7R13 (AVX2) and Intel Xeon 8488C (AVX-512BW). In such a run a shorter window that shared a lane group with a long one can change too: the group used to come back empty or truncated, and the shorter window now gets the rescue it lost. Otherwise this change leaves runs with no window that long byte-identical by construction (the next entry moves a few jobs on shorter windows). See [Correctness fixes](correctness.md#mate-rescue-lost-hits-in-a-lane-group-with-a-window-longer-than-32767-rows-810).

- **Mate rescue of a mate whose 16-bit score can pass 32767, on a short window ([#890](https://github.com/fg-labs/bwa-mem3/issues/890), all targets including both `--compat` targets).** The 16-bit batched rescue kernels add with wraparound where `ksw_align2` saturates, so on a rescue job with `len2 * A > 32767` (never at the default `-A 1`; mates of 16,384 bases or more at `-A 2`, 6,554 at `-A 5`) a window short enough for the kernels could report a different end, start, CIGAR and `XS:i` for the rescued mate, or lose the rescue. Every such job now runs `ksw_align2` over the whole window, as bwa does (under `--rescue-kmer` without its narrowing). At `-O x,0` the scalar scores corrected by [#886](https://github.com/fg-labs/bwa-mem3/pull/886) are exact within that fix's unsigned-lane gap-cost bounds and can exceed upstream bwa's; at a positive insertion open within those bounds its output matches bwa 0.7.19; bwa-mem2 v2.2.1 runs the scalar path too except on AVX-512BW, whose kernel wraps the same way (by inspection of its source, not measured). Measured on a generated 60 kb fixture at `-A 5 -B 4` with 7,600 to 8,000-base mates on Apple M1 Max (NEON), clang 19, where 32 of 64 rescued mates differed from bwa 0.7.19 before the fix and none after. Default scoring is byte-identical by construction. See [Correctness fixes](correctness.md#mate-rescue-i16-saturation).

- **Short-window mate rescue with gap costs that overflow the kernel width ([#895](https://github.com/fg-labs/bwa-mem3/issues/895), PR [#897](https://github.com/fg-labs/bwa-mem3/pull/897), all targets including both `--compat` targets).** The batched rescue kernels hold gap costs at the width selected for the job: an 8-bit open-plus-extend constant above 255 truncates, and a 16-bit gap state below -32768 wraps positive. Only windows whose rows plus the mate's length pass 32768 were kept off the kernels at such costs; every window now is: each gap needs open plus extend at most 255 on the 8-bit path, and open plus extend at most 32767 and open plus twice extend at most 32768 on the 16-bit path (summed in 64 bits). Such a job runs `ksw_align2` over the whole window, as bwa does (under `--rescue-kmer` without its narrowing), so its rescued mate's position, CIGAR, `AS`/`XS`, pairing and `MAPQ` can change to the scalar result; that result is not an exact affine-gap score where `ksw_align2`'s own unsigned gap constants overflow too. Default gap penalties, and any costs that fit the selected width, keep their routing and output by construction. Measured on a generated fixture on Apple M1 Max (NEON), clang 21, at `-O 6 -E 20000`, `-O 6,6 -E 1,20000` and (under `--meth`) `-O 6 -E 250` and `-O 6,6 -E 1,250`, with and without `--rescue-kmer`: before the fix 12 or 13 of 24 read 2 records differed from the scalar reference in each, and none after. See [Correctness fixes](correctness.md#mate-rescue-gap-costs).

- **Seed extension with gap costs the vector kernels cannot hold ([#989](https://github.com/fg-labs/bwa-mem3/pull/989), all targets including both `--compat` targets).** Seed extension routed a pair to the 8-bit or 16-bit banded kernel without looking at the gap costs. The 8-bit kernels hold each gap's open plus extend in a byte, so a sum above 255 truncated (256 became a free gap open), and the 128-bit 16-bit kernel opens a gap by subtracting open plus extend from a diagonal score as low as `min(h0, 1) + INT8_MIN` in a wrapping int16, so past `INT16_MIN` the gap opened near 32767. A pair now takes the 8-bit tier only when `o + e <= 255` on both gaps, and the 16-bit tier only when `min(h0, 1) + INT8_MIN - (o + e) >= INT16_MIN` on both (`o + e <= 32641` for a positive seed score); otherwise it takes the next tier, the scalar kernel last, which computes as bwa's `ksw_extend2` does. The 8-bit truncation changed output on every SIMD tier; the 16-bit wrap below 32768 was visible on arm64 only, since the AVX2 and AVX-512BW 16-bit kernels floor the diagonal at 0 (above 32767 the cost constant itself wraps on every tier). Output changes at those costs, where records now match bwa 0.7.19. At the default costs, and any with `o + e <= 255`, a pair keeps its tier whenever its seed score `h0` is at least `o + e - 32640`, so output without `--meth`, and every pair with a non-negative seed score, is byte-identical by construction; under `--meth` a seed score below that bound (below -32385 at any such cost) now takes the scalar kernel, and its output changes only where the 16-bit kernel's result differed from the scalar one. Measured on Apple M1 Max (NEON), Apple clang 21, on 80 simulated 340-2,000 bp reads from a 3 kb chr20 slice at six such costs: before the fix 11 to 190 of bwa's 194 records were not matched, and none after. See [Correctness fixes](correctness.md#extension-gap-costs).

- **Paired files with different read counts are an error ([#983](https://github.com/fg-labs/bwa-mem3/pull/983), first proposed in [#931](https://github.com/fg-labs/bwa-mem3/pull/931), all targets including both `--compat` targets).** When `in1.fq` and `in2.fq` do not hold the same number of reads, bwa 0.7.19 and bwa-mem2 2.2.1 warn that the 2nd file (or the 1st) has fewer sequences, align the pairs read so far and exit 0, so a mate file cut short by a failed copy passes a pipeline unnoticed. bwa-mem3 stops with an error that names the file that ended first and the reads it holds, such as `[bseq_read_fast] the 2nd file has fewer sequences: it holds 10 (paired files must hold the same number of reads)` (`[bseq_read_orig] ...` under `--legacy-reader`), and exits 1, through the same path as a malformed record: a 1st file that runs out mid-batch fails before that batch is aligned, and the output is incomplete. SAM output keeps the records of earlier `-K` batches already written; `--bam` output is left truncated, without its end-of-file block. Under `--legacy-reader`, a `.gz` mate cut short (which zlib reports as end of file) is reported as a decode error in that file, not as the shorter file, when the reader reaches the cut before the other file ends (when both mates are cut and end at the same record, the 1st file's decode error is reported); the default reader, which decodes ahead, can report the cut file's decode error where the other file is intact but shorter. With either reader the pair the cut falls in is not aligned. Paired files of equal length that read without error, single-end input and `-p` (with or without a second file) give the same output and exit status as before; under `--legacy-reader`, paired `.gz` mates that are both cut now stop before the batch that reaches the cut is aligned (a batch that filled up before the cut is still aligned), where before, unless a cut left a [malformed record](#malformed-reads-input), the pairs read so far were written and the run then failed at close. See [`mem` → Read inputs](../cli/mem.md#read-inputs).

- **SAM, BAM and CRAM read input is an error ([#1059](https://github.com/fg-labs/bwa-mem3/pull/1059), all targets including both `--compat` targets).** The FASTQ parser bwa-mem3 inherits from bwa skips to the first `@` or `>` and takes what follows as a record, so an alignment file given as reads used to come out as junk records with exit status 0. bwa-mem3 now stops with an error that names the file and its format, and exits 1. FASTQ and FASTA input is unchanged. See [`mem` → Read inputs](../cli/mem.md#read-inputs).

- **Whitespace inside FASTA sequence lines ([#1005](https://github.com/fg-labs/bwa-mem3/pull/1005), index construction).** bwa and bwa-mem2 pack a space, tab or the `\r` of a blank CRLF line inside a sequence as a 1-base hole that their own `.amb` reader cannot parse, so the index never loads. bwa-mem3 drops those bytes before packing, so such a reference now indexes and aligns, with contig lengths and coordinates that count only the remaining bytes; a FASTA without such bytes indexes byte-identically, except that a NUL byte that starts a sequence is now a hole of its own. See [Correctness fixes](correctness.md#fasta-whitespace).

(The resolve→order→chain seeding refactor that backs `--seed-order` is byte-identical in its default `off` mode; it is described in the dedicated section below rather than listed here, since only its non-`off` modes are divergent.)

(The `ksw_global2` global-alignment kernel — banded Gotoh with CIGAR traceback — gained per-architecture anti-diagonal (wavefront) SIMD implementations ([#418](https://github.com/fg-labs/bwa-mem3/pull/418)) for NEON, AVX2, and AVX-512, selected per tier. Each tier carries an int32 kernel plus a narrower int16 kernel with twice the lanes; the int16 kernel runs only where a runtime overflow-safety check proves the whole score range fits int16, and falls back to the int32 kernel or scalar otherwise. All of them are **byte-identical** to the scalar reference: same score, same `n_cigar`, and every CIGAR op — the narrower type is a speed choice, never a semantic one. This is unlike the divergent `kswv` mate-rescue kernel fixes above — the wavefront kernel changes *how* the alignment is computed, never *what* it emits, so it is **not** a divergence and preserves every equivalence claim on this page. It is noted here only so an audit of the SW-kernel files finds the byte-identity trail. The invariant is backed by a written proof (a comment atop `src/ksw_global2_wave.h`), a differential unit test against the scalar path (`test/unit/test_ksw_global2_wave.cpp`, run on every CI tier, exercising both the int16 and int32 kernels), and whole-aligner record-level parity in the CI byte-identity harness. That harness compares `mem` output record-by-record between the scalar and SIMD builds, at a fixed batch size (`-K`, per the *Batch size, `-t`, and why comparisons need `-K`* section below), over its WGS, single-end, and bisulfite read sets at each runtime SIMD tier it exercises (AVX-512BW, AVX2, NEON), and reports zero discordant records on those runs. Those runs were measured on Intel Sapphire Rapids (x86_64) for the AVX-512BW and AVX2 tiers and AWS Graviton4 (arm64) for the NEON tier, built with clang-19. The parity claim is scoped to those measured workloads, tiers, hosts, and batch setting — it is the harness's observation on this input, not an unbounded guarantee.)

### Methylation ALT projection

Introduced in [#860](https://github.com/fg-labs/bwa-mem3/pull/860).

The opt-in `--meth --alt-project {primary|keep-alt}` combination deliberately
extends the ordinary projection contract. Without `--alt-project`, the existing
methylation path is unchanged except for the two `.alt` reader changes below
(long names, and a last name with no final newline). With it, ALT source scores
can select a different primary locus, and target CIGAR, `NM`, literal `MD` and
`XM` are regenerated against the primary reference under the final hypothesis;
`AS`/`XS` remain source-earned. `XR` retains input conversion, `XG` follows the
final hypothesis, and `XL`/`OA` preserve source names even when `primary` omits
ALT dictionary entries. `XL` and `OA` follow `RG`, `SA` and `pa`, as in SAM text
and `--bam`; up to 0.19.0 `--meth` wrote them before those tags
([#1055](https://github.com/fg-labs/bwa-mem3/pull/1055)). See the
[CLI contract](../cli/mem.md#methylation-alt-projection) and
[tag contract](../methylation/tags.md#tags-after-alt-projection).

Two changes to the `.alt` reader reach runs without `--alt-project`. First,
loading `.alt` now matches contig names up to the 8192-character limit of `.ann`
names ([#860](https://github.com/fg-labs/bwa-mem3/pull/860)), so every contig
an index can carry can be flagged ALT, and the flags agree with the contigs
the `--alt-project` lift table reads from the same file. The reader used to
stop at 1023 characters and silently left a longer-named contig unflagged.
Neither upstream produces output to compare with there: bwa
exits with an error on a name that long, and bwa-mem2 writes past its 1024-byte
name buffer. An ALT contig whose name is 1024 characters or longer is therefore
now loaded as ALT in every run that loads the index from disk or attaches a
segment staged with this change, ordinary or `--meth`, with or without
projection (for a segment staged before it, see the note on staged indexes
below). Unless `-j` clears the flags, its hits are treated as ALT hits in
primary selection and MAPQ, and an `@SQ` line the aligner generates for it
carries `AH:*`. In ordinary output an `@SQ` line taken from `-H` or an index
header sidecar is written as supplied. Under `--meth` the writer always
generates its `@SQ` lines from the original reference, adds `AH:*` on ALT
contigs, and copies only `M5`, `UR`, `AS` and `SP` from a sidecar line whose
`SN` and `LN` match, so a sidecar's own `AH` is not carried over.
`--alt-project primary` writes no `@SQ` line for an ALT contig. The longer name
buffer leaves output for indexes whose ALT contig names are shorter than 1024
characters unchanged by construction, on every host and SIMD tier: a shorter
name never reaches the old limit. The second change below can still change
output for such an index.

Second, the reader now also flags the name on the last line of a `.alt` file of
bare names that has no final newline
([#1009](https://github.com/fg-labs/bwa-mem3/pull/1009)). It used to drop that
name, as bwa 0.7.19 and bwa-mem2 v2.2.1 still do, so this fixes a bug the reader
shares with both upstreams. Such a contig is now loaded as ALT in every run
that loads the index from disk or attaches a segment staged with this change:
ordinary or `--meth`, `--compat=bwa-mem` and `--compat=bwa-mem2` included (see
the [divergence list](#divergences-that-are-latent-opt-in-or-per-architecture);
for a segment staged before it, see the note on staged indexes below).
Unless `-j` clears the flags, its hits are treated as ALT hits in primary
selection and MAPQ, and an `@SQ` line the aligner generates for it carries
`AH:*`; bwa and bwa-mem2 do neither for such a file.

Only a last line with no tab reaches the fix: on a SAM-format line, such as
those in the GRCh38 `.alt`, a tab ends the name before the end of the file. If
any earlier line other than a header line (one starting with `@`) has a tab, the
file holds SAM records, and a last line with no tab and no final newline is read
as a record cut off inside its QNAME. It flags nothing, because the prefix read
so far could name another contig, a primary chromosome for instance, and the
loader prints a `[W::bns_restore]` warning naming the file. A file that mixes
SAM records with a bare last name and no final newline is read the same way.
A SAM `.alt` cut off inside the QNAME of its first record, with no whole record
before it, holds no line that marks it as SAM records, so it is read as a file
of bare names: its last line is looked up as a name and flags a contig of that
name, where the old reader dropped it. A read error while loading the `.alt`
now stops the load with an error, where it used to leave the names after it
unflagged; the `--alt-project` lift loader already failed on one.

`--alt-project` is not affected. The fix reaches only a file with no SAM record,
in which the lift loader finds no line with six fields, so `--alt-project`
refuses that file with or without the fix. In a file that also had SAM records,
a contig newly flagged ALT would no longer be accepted as a lift target and,
with no lift of its own, its hits would be dropped under `--alt-project primary`;
that is one more reason such a last line is read as a truncated record.

The flags are set when the index is loaded from disk, and a segment staged in
shared memory holds the flags of the build that staged it, like the rest of the
staged index. Before attaching, an ordinary run compares the staged ALT flags
with the `.alt` on disk (a missing `.alt` names no ALT contig), when `.ann`,
`.amb` and `.pac` are readable; when they differ
(an edited or removed `.alt`, or a segment staged by an unreleased build from
before either change for an index that has an ALT contig whose name is 1024
characters or longer, or a `.alt` file of bare names whose last line has no
final newline), it loads the index from disk
instead, so the flags it uses match the files on disk, and each run loads its
own copy until the index is dropped and restaged.
A `--meth` run reads the ALT flags it uses for chaining, primary selection, MAPQ
and `--alt-project` from the original reference's `.ann` and `.alt` on disk on
every run, so staging does not affect them there. No release from before either
change stages a segment this build attaches: the segment versions differ, so the
index is loaded from disk. `bwa-mem3 shm -d` drops **every** staged index, not
just the one to restage, so restage each index later runs need; see
[Quick start: shared-memory index](../getting-started/quick-shm.md).

Default genomic EM-seq retains conversion-blind MAPQ. Source-path repricing
precedes independent projection/grouping and SE/PE selection, with accepted real
rescue discoveries and their own window evidence included. Caps only lower
confidence at the emitted placement, to the MAPQ the shadow would write there.
For an eligible nonsecondary record with no matching shadow placement, the real
placement is retained and its MAPQ is capped at zero. A paired shadow supplies an ALT cap only from the ALT slot it
actually writes, not from another single-end-eligible ALT hit. Rescue competitor
repricing excludes the repriced placement and its prefixes using the same locus
rule as projection. It retains one deterministic best path per window column;
lower-scoring or tied distinct starts hidden by that path are not enumerated.
The approximation is conditioned on candidates this run discovered and
source-deduplicated; it is not exhaustive mirror-free discovery, independent
shadow-anchor rescue or a calibrated posterior. Explicit scoring, collapsed normalization and the existing length
eligibility rule are unchanged. ALT-free SE and pairs with neither source set
touching an ALT retain the existing route, but identity requires fixed
batch/cohort and insert-model inputs. Mixed pairs reprice both ends and have no
identity guarantee.

Validation on an Apple M2 Max (macOS, arm64, NEON; Apple clang 21.0.0) covers
175 successful synthetic alignment/container cells and 38 expected CLI refusals.
The script now holds 41 refusals (three long-prefix cells were added in review);
the whole script, with those cells, passes on an Apple M1 Max (macOS, arm64,
NEON; Apple clang 21.0.0).
Construction-derived oracles check source-score versus target-tag provenance,
mirror-free ties, forward/reverse ALT representations, target context and
nonshiftable indels, demotion, batched/scalar rescue, SAM/BAM containers,
threads, batches, cohorts and active methylation read-memoization exclusion.
Fourteen preserved-baseline comparisons cover projection-off ordinary and
methylation alignment plus ordinary projection in both modes, with nonempty
headers/records identical except command-dependent `@PG` at fixed batching and
insert inputs. Separate fixed-model ALT-free controls check projection on/off.
Both index layouts pass 1028 unit and 13 integration cases, with 14 expected
assertion failures and three Linux-only
unit skips per layout, plus one opt-in integration skip. These results do not
establish x86 or Linux execution, whole-genome cost, performance or biological
accuracy for methylation ALT projection.

### Batch size, `-t`, and why comparisons need `-K`

Any equivalence claim on this page is implicitly a claim **at a fixed batch size**, and the default batch size is `chunk_size × -t`. That is inherited: `bwa`, `bwa-mem2` and bwa-mem3 all compute it the same way. It matters because batch boundaries are not purely a scheduling concern — `mem_pestat` estimates the paired-end insert-size distribution from whatever reads happen to land in a batch, and those percentile bounds feed pairing, mate rescue and MAPQ. Change the partition and a small number of records can change with it.

Two consequences:

- **`bwa-mem3 -t N` must be compared against `bwa-mem2 -t N`**, not against `bwa-mem2 -t M`. Comparing across thread counts measures the batching, not the aligner.
- **Pass `-K` to both sides** if you want the comparison to be independent of `-t` altogether. `-K` pins the batch target for reproducible partitioning, is never capped, and is the reason it exists in all three tools. (It is a target, not a hard delivered-base limit — the reader finishes the record it is on — but all three tools round it the same way, so the partition matches.) Within a batch, bwa-mem3 also cuts the last part of each multi-threaded pass into smaller work items whose boundaries depend on `-t` ([Performance → Thread idle tail](performance.md#thread-idle-tail-pr-590)), so which reads share a SIMD lane group changes with `-t` even at a fixed `-K`. That does not change bwa-mem3's output: each pair's banded-extension result is independent of its lane group ([#565](https://github.com/fg-labs/bwa-mem3/pull/565)), each batched `kswv` mate-rescue result is independent of its lane group, and each pair's 8-bit or 16-bit kernel is chosen from that pair alone. Lazy `score2` relies on the scalar `ksw_align2` equivalence only at its admitted 8-bit, non-`--meth` scoring, at every gap open (at `-O x,0` since [#886](https://github.com/fg-labs/bwa-mem3/pull/886) made `ksw_align2` exact there and [#887](https://github.com/fg-labs/bwa-mem3/pull/887) lifted the [#868](https://github.com/fg-labs/bwa-mem3/pull/868) gate). So, by construction, bwa-mem3's records at a fixed `-K` do not depend on `-t`, by default and under both `--compat` targets. Measured, unsorted output at a fixed `-K` was identical at `-t 1`, `-t 7` and `-t 16` on a 5M-pair WES slice (hg38), default and `--compat=bwa-mem`, on AWS Graviton 4 (arm64, NEON tier) and AMD Zen 5 (x86-64, AVX-512BW tier), and `test/regression/thread_determinism.sh` checks `-t 1`, `-t 3` and `-t 4` over several batches in CI (see [Performance → Thread idle tail](performance.md#thread-idle-tail-pr-590)).

`--chunk-cap` (off by default) bounds the auto-scaled batch and therefore re-partitions the input; it is opt-in for exactly this reason, warns on stderr when it engages, and is implied by `--fast`. A run with `--chunk-cap` in effect is **not** byte-identical to `bwa`/`bwa-mem2` at the same `-t`. See [`mem` → `--chunk-cap`](../cli/mem.md) and [Aligning → `-K`](../user-guide/aligning.md).

### Seed ordering (`--seed-order`, opt-in)

`--seed-order off` (the default) preserves byte-identical output. The internal resolve→order→chain refactor that enables it was verified to be bit-for-bit identical to the previous code path across single-end, paired-end, and threaded runs.

`--seed-order local-longest` (and the unadvertised advanced modes `global-longest`, `absorb-count`, `most-absorb`) are **opt-in** and are **not byte-identical**. They reorder each read's SA-resolved seeds before chaining so that the longest seeds anchor chains first; contained shorter seeds are then absorbed rather than extended. The output shift is non-trivial: secondary alignments, `XA:Z:`, `XS:i`, and `HN:i` can all change, and a small number of primary alignments may shift as well.

Accuracy on an easy simulated profile (holodeck, ~94.4 % F1) is flat relative to `off`. Hard-data F1 validation on divergent/indel-rich reads and GIAB benchmarks is **not yet complete**. Because the accuracy gate is not fully passed, all non-`off` modes remain opt-in only; the default stays `off`. See [Optimization checklist → Reorder seeds longest-first](../best-practices/optimization-checklist.md#6-reorder-seeds-longest-first---seed-order-local-longest) for usage guidance.

## Declared divergence catalog

The divergences described above are tracked as a structured [registry](../performance/benchmarks.md#release-validation) (`expected-divergences.yaml`). Each carries a per-sample concordance-drift budget that the benchmark gates against on every run — a new bwa-mem3 build that drifts beyond its budget fails CI rather than silently shipping a regression. The table below is generated from that registry; do not edit it by hand (see [Benchmarks → Per-release concordance history](../performance/benchmarks.md#per-release-concordance-history) for how it is regenerated).

> **⚠️ This catalog predates the 0.7.1 parity restoration and is pending regeneration.**
> Its `FG-PRIMARY-DRIFT` row still attributes primary drift to [#123](https://github.com/fg-labs/bwa-mem3/pull/123)
> and to per-architecture SIMD `score2`/MAPQ convergence. That second mechanism did not surface
> on the three cells re-measured for 0.7.1 — NEON and x86 came out byte-identical there — but it
> is not hypothetical: `panel-twist-5M` turned up one record where the AVX-512BW and NEON 8-bit
> `kswv` kernels produced a phantom `XS` that AVX2 did not
> ([#290](https://github.com/fg-labs/bwa-mem3/pull/290), fix still open). On the default path the
> `#123` drift is **resolved in 0.7.1**
> ([#256](https://github.com/fg-labs/bwa-mem3/pull/256), [#257](https://github.com/fg-labs/bwa-mem3/pull/257),
> [#261](https://github.com/fg-labs/bwa-mem3/pull/261), [#268](https://github.com/fg-labs/bwa-mem3/pull/268))
> on the slice re-measured so far. `FG-SUPP-ADDITIONS` tracks the [#127](https://github.com/fg-labs/bwa-mem3/issues/127)
> extra supplementaries; its row below has been **hand-updated ahead of regeneration** to carry
> the [+0 result](#additional-supplementary-alignments-resolved) measured on a
> [#268](https://github.com/fg-labs/bwa-mem3/pull/268)-carrying build, which is why it reads
> `RESOLVED` where the registry still says `TBD`. That resolution is scoped to the three
> measured cells (`wgs-5M`, `wes-5M`, `hic-1M`, on x86); the remaining samples have not been
> re-measured. Its `samples` and `budget_%` columns are inherited unchanged from the
> un-regenerated registry, where `samples = all` and `budget_% = 0.0000` mean this class
> contributes nothing to the *primary*-concordance drift budget — they are not a validated
> zero-tolerance gate across every sample.
> The [divergence registry](../performance/benchmarks.md#release-validation) (which still carries
> `pr: TBD`, `samples: []`, and `expected_drift_pct: 0.0` for this entry) must be updated and
> re-run against a 0.7.1 build and its budgets tightened. Until that lands, only the
> `FG-SUPP-ADDITIONS` row's `pr` and `summary` cells reflect current behavior — they are the
> hand-update. Read the rest of the table as the pre-0.7.1 state: the other two rows in full,
> and that row's `samples` and `budget_%` columns.

<!-- FG-DIVERGENCE-CATALOG:start -->
| id | pr | affected | samples | budget_% | summary |
| --- | --- | --- | --- | --- | --- |
| FG-PRIMARY-DRIFT | fg-labs/bwa-mem3#123 | primary_alignment | wgs-5M, wes-5M, panel-twist-5M, smoke-1M | 0.1000 | Per-architecture SIMD score2/MAPQ convergence (#21, #26, #28-#31) and deterministic tie-break ordering (#123) shift MAPQ, CIGAR, or position on a small fraction of primary alignments relative to bwa-mem2 v2.2.1. Where each read maps is preserved; the affected reads differ in placement detail, and the set varies by SIMD architecture. |
| FG-METH-DIVERGENCE | fg-labs/bwa-mem3#90 | meth_alignment | meth-twist-emseq-5M, smoke-meth | 1.5000 | Bisulfite (--meth) mode against the bwameth.py baseline diverges beyond the ignored YD/XM/XG tag set (Bismark-compatible XR/XG/XM tags and C->T/G->A conversion handling), giving a larger but still-bounded concordance drift on methylation workloads. `--meth` also defaults to the `--meth-seed-prune=spec30` seed prune ([#441](https://github.com/fg-labs/bwa-mem3/pull/441); see [features](features.md#--meth-seed-prune-bisulfite-seed-prune)), so its output is not byte-identical to pre-prune `--meth` releases; truth-based accuracy is unchanged at `mapq ≥ 20`, and `--meth-seed-prune=off` restores the pre-prune seeding. |
| FG-SUPP-ADDITIONS | RESOLVED | supplementary_alignment | all | 0.0000 | Earlier builds emitted additional supplementary (split/chimeric) alignments vs bwa-mem2 v2.2.1 (e.g. wes-5M: 5123 vs 5118). Re-measured 2026-07-24 on `e722ed0`: **+0** on wgs-5M, wes-5M and hic-1M (x86; the other samples have not been re-measured), with the complete alignment-record stream byte-identical (MQ/HN stripped; header lines not compared) across 22.5 M records incl. 436 k supplementary. Primary alignments were unchanged throughout. |
<!-- FG-DIVERGENCE-CATALOG:end -->

## Per-PR audit trail

The declared divergence catalog above calls out the fork changes that actually
affect output. For the fork changes that were *proposed back upstream* — and
where each stands — see [Fork changes vs. upstream](../reference/pr-catalog.md);
the exhaustive per-PR change list lives in git history and the GitHub PR list, not
in a hand-maintained table.

---

**See also:**
[Overview](overview.md) ·
[Correctness fixes](correctness.md) ·
[Performance improvements](performance.md) ·
[Features](features.md) ·
[Fork changes vs. upstream](../reference/pr-catalog.md)
