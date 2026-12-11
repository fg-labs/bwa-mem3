# Equivalence with bwa-mem2 (bit-identity)

This page's bwa-mem2 comparisons concern `mem`, not the short-read `aln` command.
Without `--meth`, `--short-insert`, `--ref-span-insert`, `--known-snvs` or `--exact-rescue-window`, [`aln`](../cli/aln.md) targets stock bwa 0.7.19
`aln` + `samse`/`sampe` record identity, excluding program-header naming and the
strict input/error handling documented there. Opt-in `aln --short-insert` changes
paired insert-size calibration, pairs mates with coincident starts, measures the shortest
allowed outer span from `-q`-trimmed reads ([#811](https://github.com/fg-labs/bwa-mem3/pull/811)) and widens mate rescue to overlap the anchor, and can change pair selection, proper-pair flags, MAPQ and rescued
mates, with or without `--meth` ([#752](https://github.com/fg-labs/bwa-mem3/pull/752)). Opt-in `aln --ref-span-insert` ([#765](https://github.com/fg-labs/bwa-mem3/pull/765)) measures paired inserts from
alignment reference spans instead of read lengths and can change the same outputs; it is covered by unit tests (including end-to-end CLI runs), and no concordance measurement exists for it. Opt-in
`aln --exact-rescue-window` (the default under `--meth`) rounds the mate-rescue window outward
instead of truncating it and can change rescued mates, their CIGARs, MAPQ and proper-pair flags
([#779](https://github.com/fg-labs/bwa-mem3/pull/779)).
Opt-in
`aln --known-snvs` credits known SNV ALT alleles and can change placement, MAPQ, flags and
alternative hits at the sites, and adds `XV:Z` ([PR #770](https://github.com/fg-labs/bwa-mem3/pull/770)).
Since [#799](https://github.com/fg-labs/bwa-mem3/pull/799), plain `--known-snvs -N -R` recovers
competitors when an ALT adds or improves a locus, including a tie with the read's existing best;
if no window adds or improves a locus, the stock record still stands. Without `-N`, a contributing
tied ALT can tighten the difference ceiling and remove the loci that justified an `-R` stop. If
the retained distinct best loci no longer exceed `-R` and worse hits still fit the merged score
window, recovery can restore `X1`/`XA` competitors and lower MAPQ; an already-`-m`-stopped read
remains incomplete without another search ([#799](https://github.com/fg-labs/bwa-mem3/pull/799)).
Plain known-SNV reruns keep
the original discovery difference budget: under explicit `-e`, reducing it to the merged retention
ceiling could prevent discovery of a longer deletion that still passes that ceiling. Since
[#815](https://github.com/fg-labs/bwa-mem3/pull/815), a second ALT-window search follows the same
rule, and under positive `-e` the first ALT-window search also keeps that budget on its first hit
(it still takes its score cut and `-R` stop, though its `-R` count can include best-score rows
past the ceiling, which the merge drops). A longer deletion within the merged ceiling is then
within the window search's discovery budget, though that search can still stop on `-R` before it
reaches the deletion; a stop within the merged best plus `-M` runs the window search again. The
main search's first pass keeps stock's first-hit ceiling, so since [#894](https://github.com/fg-labs/bwa-mem3/pull/894), under positive `-e`, without `-N`, a
read a window contributes to is searched again on the reference with its full difference budget (the
merged score cut, no ceiling) whenever that ceiling is below `-n`; the reference search then runs
with the same difference budget as the window searches. If only that rule ran the second search and
the windows then add nothing to it, the read keeps its stock record, so a site among a deletion's
deleted bases, which counts as covered, no longer adds that deletion on its own. Reads no window
contributes to keep stock's first pass. The two indexes can still find different long deletions in
two cases. The budget bounds a deletion's extension only where the partial match occurs at least
`-d` times in the index being searched, so the much smaller window index can extend a deletion past
what `-n` allows where the reference cannot. And a main search that ended on its `-R` stop is not
searched again for the deletion bound while the merged best still has more than `-R` loci: only that
stratum is kept, and a second search, which takes no `-R` stop, could leave the read incomplete
(`-m`, the 256-locus cap) where the stop left it credited. Under positive `-e` without `-N`, the
window search and every second search also let no row past their own ceiling (their first hit's
differences plus one) hide a row within it that shares its suffix-array interval, as two alignments
ending at the same reference base do; stock's duplicate check and interval shadowing assume the
first row is kept. Rows within a search's own ceiling keep stock's rules, also where the merged
ceiling is tighter, and under `-N` every search keeps them. On either index the merged cuts decide
what is retained: without `-N`, with more than `-R` loci at the merged best only that stratum is
kept, as stock keeps it, so a worse deletion is dropped wherever it was found. Qualifying original
and recovered hits now contribute to the final merge, so such a deletion can remain in
`X1`, `XA` and pairing candidates. The `--meth --known-snvs` main search likewise keeps its
original discovery difference budget under positive `-e`, while the top-2 ceiling still filters
retention and `-R` counts. Tightening discovery could otherwise omit an inexpensive longer
deletion that belongs in the retained window; ordinary searches keep their prior cut behavior
([#799](https://github.com/fg-labs/bwa-mem3/pull/799)). Known-SNV methylation main searches decide
ALT-window fit from the requested gap limits, before the batch discovery gap-open clamp. A read
outside that fit rule stays uncut both alone and beside longer reads. This removes batch-dependent
fit eligibility and can change completeness and conversion-blind MAPQ; it is not an output-equivalence
claim for those reads ([#799](https://github.com/fg-labs/bwa-mem3/pull/799)).
Under `--meth --known-snvs --meth-context cpg`,
the window generator excludes non-site-covering rows before they set a best
or displace a covering row. This can restore a previously lost gapped ALT alignment and change
placement, CIGAR, costs or confidence. The ordinary main search and non-CpG generator do not use
this new coverage guard. The CpG generator also uses the original same-contig neighbor outside
an ALT window when scoring its edge base; missing or ambiguous neighbors do not enable conversion.
This restores genomic-context costs at synthetic boundaries, including on cache reuse, and can
retain a competitor previously dropped by the generator's cut
([#799](https://github.com/fg-labs/bwa-mem3/pull/799)). Known-SNV generator and main searches also retain bounded same-locus
alternatives with fewer differences. After fixing the final limits, the main search selects the
cheapest eligible row at each locus, so a cheaper over-ceiling row cannot hide a valid gapped
competitor ([#799](https://github.com/fg-labs/bwa-mem3/pull/799)). This can change `X1`, `XA`, MAPQ
and pairing candidates even when no candidate covers a site; alternatives do not multiply locus
counts. Exhausting their storage also marks an off-site read incomplete. Ordinary `--meth`
without known SNVs keeps cost-first selection.

Opt-in `aln --meth` ([#749](https://github.com/fg-labs/bwa-mem3/pull/749), [#750](https://github.com/fg-labs/bwa-mem3/pull/750)) changes search,
refinement, accounting and tags and is not stock or MEM-equivalent. The MEM
methylation accuracy/performance evidence on this site does not establish those
properties for the rewritten `aln --meth` path. Its stock-shaped MAPQ is a heuristic
on retained loci, not a guarantee of exhaustive discovery. For EM-seq with `genomic` scoring its
MAPQ is by default capped at a conversion-blind MAPQ, with a lowered record's uncapped MAPQ in
`YQ:i`; `--meth-mapq scoring` turns the cap off ([PR #816](https://github.com/fg-labs/bwa-mem3/pull/816)).
Under `--known-snvs` the cap also counts an ALT-window placement that `-n` (or `-k`) drops only for
its mirror mismatches, as `collapsed` does, so it can lower MAPQ and the `XV:Z` twin MAPQ
further. A newly capped record gains `YQ:i`; an existing `YQ:i` still holds the uncapped MAPQ.
No other field changes ([PR #820](https://github.com/fg-labs/bwa-mem3/pull/820)).
The cap takes each locus at its cheapest row with the mirror cell free among the rows available
to it (`collapsed`'s order over those rows), not at the row the `genomic` search keeps there,
including retained mirror-free rows from ALT-window searches. A separate `collapsed` run need not
keep the same row: at an ALT window without a search path, `genomic` realignment can omit the row
that run would keep. Where a locus has several rows, the cap can differ from that of
earlier versions ([PR #821](https://github.com/fg-labs/bwa-mem3/pull/821)).
In paired-end runs the cap reruns the pairing `collapsed` makes, from the main hits `collapsed`
draws for its ends, at its single-end MAPQs and with the insert size it infers, so paired-end
MAPQs can differ from those of earlier versions. The shadow excludes genomic hits outside the
mirror-free score cut and evaluates pairing when mirror-free counts fit `--max-occ`, even when
genomic counts do not. Fitting `--max-occ` is not enough on its own: both ends' mirror-free
strata must be known (no partial mirror table, none the stock cuts or, under `--known-snvs`, the
ALT-window search's own cuts may have left out) and every row
the shadow admits must have a cost that fits the pairing's score field; otherwise both caps are 0.
A changed cap can add or remove
`YQ:i`; an existing `YQ:i` still holds the uncapped MAPQ. Under `--known-snvs`, the `XV:Z` twin
MAPQ can change too. Placement and all other fields are unchanged. That version did not replay
mate rescue ([PR #822](https://github.com/fg-labs/bwa-mem3/pull/822)); the cap now also reruns
`collapsed`'s mate rescue of a pair `collapsed` leaves improper (where stock runs it: not under
`-s`; see the [`aln` reference](../cli/aln.md)), which lowers the anchor's MAPQ
as well, so such pairs' MAPQs can be lower than in earlier versions
([PR #823](https://github.com/fg-labs/bwa-mem3/pull/823)). A pair with an incomplete end (one whose
search was cut short, such as by its lookup or CIGAR budget; it has MAPQ 0) is not rerun. When
neither end's mirror-free strata are unknown, each end keeps its single-end conversion-blind cap;
otherwise both ends are capped at 0, as for a complete pair.
At an ALT window without a search path, realignment still uses `genomic` scoring, so a row
`collapsed` would keep there can be missing.

Since [#777](https://github.com/fg-labs/bwa-mem3/pull/777), an `aln --meth` read whose pending
candidate rows exceed its remaining SA lookup budget makes at most 64 more SA lookups at that
batch, without exceeding the budget, to choose its best-known placement (rows of intervals it has
already looked up cost no lookups). Such incomplete reads have
MAPQ 0 and omit `X0`/`X1`/`XA`; their `POS` and `CIGAR` can differ from the previous
implementation. Under `--known-snvs`, an ALT-window horizon at or below `B + M` marks the genomic
result incomplete before confidence calculation and pairing, including the twin searches
([#799](https://github.com/fg-labs/bwa-mem3/pull/799)). Rows at the horizon may be missing. This
check applies even after an `-R` stop because preloaded candidates can remain at that stop or
beyond it; under `-N` or without a retained row, any finite horizon is insufficient. A retained
placement from truncated discovery therefore cannot certify a unique high-MAPQ hit.

Historical comparisons on ultrashort 5-base and EM-seq slices, each containing 1 million read
pairs, found changed MAPQ-0 placements and some ends that lost their MAPQ-0 placement and became
unmapped. Those comparisons found no end crossing MAPQ 20 and no proper-pair flag changes. These
observations are limited to those slices on an Intel r7i.4xlarge host (x86_64, AVX-512 tier), built
with clang 19.1.7. They do not establish concordance rates for other inputs, hosts or SIMD tiers.

Since [#782](https://github.com/fg-labs/bwa-mem3/pull/782), `aln --meth` drops a refined window
whose original-reference alignment has more differences than the read's `-n` limit allows (an
integer `-n`, or the per-length limit a fractional `-n` gives), as stock aln never reports such a
hit. Differences are mismatches plus gap opens, plus gap extensions unless `-e` is positive;
conversions are free. A dropped window is not a locus, so it no longer counts toward `X0`/`X1` or
MAPQ and is never paired. An affected read can change its primary `POS`/`CIGAR`, `MAPQ`,
`X0`/`X1`/`XA`, or become unmapped (`0x4`); in paired-end runs its mate's placement, mate fields
and proper-pair flag can change through pairing. On ultrashort EM-seq and 5-base slices (1 million
reads or pairs each, hg19, an x86_64 AVX-512 host, clang 19.1.7), 0.61% to 1.46% of ends changed
and 0.32% to 0.47% became unmapped; unlike the comparisons above, ends crossed MAPQ 20 in both
directions, mostly downward ([measured table](https://github.com/fg-labs/bwa-mem3/pull/782)).
Output without `--meth` is byte-identical by construction: the check runs only in the `--meth`
refinement.

Since [#784](https://github.com/fg-labs/bwa-mem3/pull/784), `aln --meth` scores each converted-search
row on the original reference along the search path that found it (its gaps, with strict
mismatches) instead of ranking a reward-refined window alignment, so the `-n` check above applies to
the path's counts. A row whose seed has more strict differences than `-k` allows is also dropped,
and `--meth` refuses `-o` above 4 and `-e` above 255. Window realignment remains for mate and cap
rescue and for `--known-snvs` candidates without a path. An affected read can change its primary
`POS`/`CIGAR` (including `NM`/`MD`/`XM`), `MAPQ`, `X0`/`X1`/`XA`, `XV`, or become unmapped (`0x4`);
in paired-end runs its mate's placement, mate fields and proper-pair flag can change through
pairing. On ultrashort EM-seq and 5-base slices (200,000 reads each, hg19, an x86_64 AVX-512 host,
clang 19.1.7), 0.095% (EM-seq) and 0.142% (5-base) of reads changed, most of them from the `-k`
filter; the incomplete-read rate was unchanged. Output without `--meth` is byte-identical: the
stock instantiation of the search is unchanged, and only the `--meth` one records a path.

Since [#785](https://github.com/fg-labs/bwa-mem3/pull/785), an `aln --meth` search without `-N`,
negative penalties or `--known-snvs` takes stock aln's cuts from its best verified row cost `B`: it
stops past `B + M`; once the best stratum is complete it applies stock's top-2 difference ceiling
(the fewest differences among the rows at `B`, plus one), and the finish drops retained rows above
that ceiling; and more than `-R` best loci within the ceiling (under TAPS/5base neutral scoring,
only those with the fewest conversions among them) end the search as a complete repeat
with the full best count in `X0` and no `X1`. An affected read can change its `MAPQ` and
`X0`/`X1`/`XA`, can become complete where the lookup budget previously left it incomplete (and so
gain `X0`/`X1` and pairing), and in paired-end runs can change its mate's placement, mate fields and
proper-pair flag through pairing. On ultrashort EM-seq and 5-base slices (200,000 reads each, hg19,
an x86_64 Sapphire Rapids host at its default AVX-512BW dispatch tier, clang 19.1.7), the reads complete both with the cuts and in an uncut
search with a 65,536-row lookup budget were identical. Against the previous implementation, 4.3% (EM-seq) and 3.1% (5-base) of reads changed, almost all of them reads the lookup
budget had left incomplete (the incomplete-read rate fell from 8.52% to 4.32% and from 10.48% to
7.49%), plus about 11 EM-seq reads per million whose competitor exceeded the ceiling (MAPQ 23 to
37). With `--short-insert`, a repeat end now keeps all its best loci
for pairing, which can raise the proper-pair rate and peak memory. Output without `--meth` is byte-identical: the cuts run only in the `--meth` search.
Under `--meth-mapq conversion-blind` (the EM-seq `genomic` default since [#816](https://github.com/fg-labs/bwa-mem3/pull/816)) the search, its
cuts and its limits are those of `--meth-mapq scoring`; the MAPQ cap only observes it, so every
field but `MAPQ` and `YQ:i` is the same as with `--meth-mapq scoring` by construction, except that
under `--known-snvs` the `XV:Z` twin MAPQ can also differ. The cap is
computed from stock's selection on costs with the mirror cell free (as `collapsed` scoring makes it,
top-2 ceiling on mirror-free differences included). Where the cuts first apply, the search
decides whether they can have pruned a row that selection needs (the mirror-free best can have
more differences than the genomic best when the genomic best is gapped, or a `-R` stop can come
before the mirror-free strata are complete); if so, the cap is 0, for both ends of a pair. Where a
mirror-free run's own `-R` stop comes before the search's, the selection is taken from the rows
resolved at that stop, which are the mirror-free run's. A single-end read that ends on a
saturation certificate ([#786](https://github.com/fg-labs/bwa-mem3/pull/786)) ends there in both
modes; the cap is 0 unless that selection is complete there, and such a read's MAPQ is 0 already
unless it is a repeat with one best locus (`-R` below 1). The
paired-end mirror-free pairing uses only the loci of that selection, and runs even where an end's
stock loci exceed `--max-occ` (so stock pairing does not) but its loci in that selection do not.
Under `--known-snvs` the ALT-window search, which takes cuts of its own, also hands the read its
mirror-free rows over a site. A horizon at or below `B_mf + M` leaves those strata unknown and
caps MAPQ at 0, even after a genomic or mirror-free `-R` stop; under `-N` any finite horizon does
so. As for genomic rows, rows at the horizon may be missing
([#799](https://github.com/fg-labs/bwa-mem3/pull/799)).

**Historical measurements:** the following chr22 results predate both the best-stratum-complete
certificate rule and the revised 179-locus count-reporting contract in #786. Their zero-cap counts, MAPQ and
record-agreement results describe those earlier builds, not validation of the revised behavior.
Measured on a chr22 EM-seq simulation (40,000 reads or pairs per run, 40 and 150 bp, single and paired end; Apple M2 Max,
macOS arm64, NEON, clang 21): every field outside `MAPQ` and `YQ:i` matched `--meth-mapq scoring`
at the default penalties and with `-M 5 -O 3 -E 1`, `-M 1 -O 3 -E 1`, `-M 2 -O 5 -E 2`, `-e 3`,
`-e 3 -E 1`, `-R 1`, `-R 2`, `-n 8`, `-l 32 -k 0`, `-m 300`, `-N` and `-M 0`, and no conversion-blind MAPQ
was above `scoring`'s. At the default penalties 17 of 40,000 reads at 40 bp single end and 6 of 40,000
pairs at 40 bp had their cap set to 0 for strata the search may have left incomplete (none at 150 bp);
at `-M 5 -O 3 -E 1`, 34 and 16, and 2 of 40,000 pairs at 150 bp. The single-end counts were 2 and 7
before saturation certificates ([#786](https://github.com/fg-labs/bwa-mem3/pull/786)); the added
reads had MAPQ 0 already, and the cap lowered the same records as before (728 and 1,108). Reads whose mirror-free best has more
than `-R` loci, where a mirror-free run stops but the search goes on, are no longer among them: their
caps come from the rows resolved at that stop. Against `--meth-scoring collapsed` itself, no
conversion-blind MAPQ was above `collapsed`'s at the same placement in any of those runs, single
or paired end, but one 40 bp paired record at `-m 300`: there `collapsed`'s own search spends its
`-m` work budget on other reads than the `genomic` search does (8,412 incomplete reads against
8,550), so its insert-size estimate differs slightly from the one the cap infers from the
`genomic` search, and that difference moves a suboptimal pair across stock pairing's `10 × M`
threshold (at the default `-m` the two estimates are the same). At the default penalties the
conversion-blind MAPQ equals `collapsed`'s for 39,987 of 40,000 and 79,861 of 80,000 records at
40 bp (single, paired end) and 40,000 of 40,000 and 79,999 of 80,000 at 150 bp; the rest are
records where `collapsed`'s MAPQ is above the `genomic` one (the cap never raises a MAPQ) or where
`collapsed` places the end elsewhere. These are observations from those runs, not a bound for
all inputs.

Under `--ref-span-insert`, an end whose mirror-free selection is unknown supplies neither an insert
observation nor a reference span for the collapsed estimate's lower floor. Its known mate's span
still contributes when the pair is otherwise eligible; a pair `--known-snvs` excludes from the
collapsed estimate (an ALT-credited pair) contributes neither end. Correcting this floor can change the collapsed estimate or its previous-batch
fallback, and thus other pairs' conversion-blind MAPQs and known-SNV twin MAPQs. The genomic
estimate and the ordinary read-length floor are unchanged.

Since [#786](https://github.com/fg-labs/bwa-mem3/pull/786), a single-end `aln --meth` read that
takes those cuts verifies its rows stratum by stratum and can end on a saturation certificate
only once its best stratum is complete (so the best loci and stock's top-2 difference ceiling
are final): a *repeat* (more than `-R` best loci, using the fewest conversions under the TAPS/5base
tie-break) or a *crowded* read (a unique best with at least 255 retained worse loci, excluding
stock's MAPQ-25 case of a best hit whose mismatches equal `-n`). See [`aln`](../cli/aln.md) for
the conditions. A repeat reports the full best count in `X0` with no `X1`. Its MAPQ is 0 with multiple best loci; at `-R 0`, one best
locus can certify with positive stock MAPQ. Its primary (`POS`, `CIGAR`, strand) is selected by
rejection sampling over eligible best rows, with a reservoir draw among retained best loci after
256 unsuccessful attempts. A crowded read has MAPQ 0 and reports the verified count in `X1`
(a lower bound); its `XA` is omitted regardless of the XA cap, since unverified worse loci could
leave it partial. A separate *saturated* certificate can end a TAPS/5base neutral search with at
least 179 retained best-cost loci, a positive `-M` and the best cost below the mismatch-only cost of
the read's derived difference limit (excluding stock's full-`-n` MAPQ-25 case), after the ordinary
repeat/crowded predicates. It retains exact
`X0` and the fewest-conversion primary set, but omits `X1` and `XA` regardless of the XA cap:
MAPQ saturation alone does not finalize a worse-locus count. The internal counts still give
MAPQ 0 through the stock formula, without an incomplete flag or a forced-MAPQ path. Its primary
is a reservoir draw among the fully verified conversion winners, not the earlier 179-as-repeat
rejection draw, so the same seed need not reproduce that revision's primary position or derived
tags. It is counted separately from repeat, crowded and incomplete reads. Conversion-blind is
not accepted for the TAPS/neutral scoring this kind requires. An unfinished best stratum can
also change the conversion winner and either count, so incomplete reads do not claim `X0` or
`X1` even as lower bounds.
Certificate-enabled reads keep the ordinary lookup budget (4,596 rows) by default.
`--meth-cert-budget` sets it; a larger budget can complete more reads, and output changes only when
it is given ([#836](https://github.com/fg-labs/bwa-mem3/pull/836)). The budget marks a read
incomplete when required work remains, not merely when the final interval fills it exactly. A read
that no certificate can end within the budget's remainder binds early, as reads without certificates
do: at most 64 more SA lookups, taken in the order its hits were found, then incomplete at MAPQ 0
(intervals it has already looked up, when reached before a lookup stop, are verified without new
SA lookups; hits after a stop are not verified). A read already marked incomplete by `-m` is never
certified, so it binds whenever its pending rows cannot fit. That
check runs when the rows are flushed; a read that passes it but runs out of budget before a
certificate ends it or its required rows are verified is incomplete at MAPQ 0 too, after rows taken
in verification order. Earlier
CPU, incomplete-read and simulated-truth measurements predate this revision and are not current
performance claims.
Paired-end `--meth` reads do not use certificates, so certificates do not change their search; their
MAPQ and `YQ:i` can still change through the conversion-blind cap described above (an end with
unknown mirror-free strata caps both ends at 0). Output without `--meth` is byte-identical by
construction: certificates run only in the `--meth` search.

Since [#787](https://github.com/fg-labs/bwa-mem3/pull/787), an `aln --meth` search that has found
no hit in its exact stratum can end on a proof that the read has no alignment within its
difference limit (see [`aln`](../cli/aln.md) for the conditions: only under the stock cuts, so not
with `-N`, a negative penalty or `--known-snvs` with at least one SNV allele, and not under a
positive `-e`). The proof is
tried only on a read with 1 or 2 differences to spare over the absent-substring bound of the whole
read, or exactly 1 when its limit is 3 or 4.
A proven read ends with no hit, as the full search would, so a read whose search used to finish is
unchanged. A no-hit read that is proven, whose search used to stop at the `-m` work bound,
incomplete, is now complete; one outside that spare range is not tried, so if its search stops at
the `-m` bound it stays incomplete, as before. In paired-end runs a proven end can then be placed by
mate rescue, which can change the rescued end's `FLAG` (including strand, unmapped,
mate-unmapped and proper-pair bits), `RNAME`, `POS`, `CIGAR`, `MAPQ`, `SEQ`/`QUAL` orientation,
alignment tags (`XT`, `NM`/`CM`, `MD`, `XN`, `X0`/`X1`/`XA`) and enabled `XG`/`XM` tags. Its
mate's `MAPQ`, both ends' `SM`/`AM`, mate fields and `FLAG` can change too. Conversion-blind
capping can also change `YQ:i` presence or value. Validated on this revision against its parent
on hg38 with clang 19.1.7, `aln --meth=emseq -t 16`: on 1 million reads of NA12878 EM-seq, Twist
EM-seq and simulated 2x150 EM-seq, each single-end and as pairs, and on 20,000-read mouse and
E. coli sets of 50, 68, 100 and 150 bp, output was byte-identical (md5 of non-`@PG` lines) with
equal incomplete counts, on x86_64 Sapphire Rapids at the AVX-512BW tier and with
`BWAMEM3_FORCE_TIER=avx2`, and on x86_64 Zen 4 at the AVX-512BW tier (every set), and on arm64
Graviton4 with NEON (the NA12878 and Twist pairs, and the single-end NA12878, Twist and 2x150
reads). No pair changed on these sets. This is an observation on these inputs, not a general
guarantee: input where proven ends meet a binding `-m` can change as described above.
Output without `--meth` was byte-identical under #787, whose proof ran only in the `--meth`
search.

Since [#790](https://github.com/fg-labs/bwa-mem3/pull/790), plain `aln` (no `--meth`; not under a
positive `-e`, nor with `--known-snvs`, nor with penalties whose search scores might not fit its
stack) can also end a read with no exact occurrence on the same proof, run on the plain index.
Such a read ends with no hit, as its full search would, so the output is meant to be unchanged. On
1 million single-end reads and 1 million pairs (also with `--short-insert`) of ultrashort EM-seq
and 5-base reads aligned unconverted to hg19 (an x86_64 host at the AVX-512BW and AVX2 tiers,
clang 19.1.7), plain output (non-`@PG` lines) was byte-identical to #787 and to stock bwa 0.7.19
(`aln` with `samse`/`sampe`); on 1 million synthetic pairs per chemistry on hg19 chr22 (Graviton4,
arm64, NEON tier; compiler not recorded) it was byte-identical to #787. With the cost gate as it
now is (decided on a trial of 4,096 attempts), plain output was byte-identical to #787 in every
run of these cells: on hg38, 1 million single-end reads and 1 million pairs of unconverted EM-seq
and of whole-genome reads (HG00096), with the index attached from shared memory (the single-end
reads also with it loaded privately); and on hg38 chr22 indexed alone, 1 million synthetic 70-base
reads with 1-2 or 6-7 substitutions (an Intel Sapphire Rapids r7i.4xlarge, x86_64 with AVX-512,
and an AWS Graviton4 r8g.4xlarge, arm64 with NEON, both built with clang 19.1.7; plain `aln` has
no SIMD-tier dispatch; the proof on in some cells, off in others). These are observations on those
runs, not a guarantee for other inputs.

Since [#799](https://github.com/fg-labs/bwa-mem3/pull/799), `aln --meth` ranks equal-cost rows
at a locus by fewest differences before applying the applicable TAPS/5base conversion tie-break
and reference-before-ALT ordering. This can change the retained alignment, `MAPQ` and
`X0`/`X1`/`XA`, including without `--known-snvs`. In the reported 1-million-pair hg19 EM-seq
and 5-base comparisons on Sapphire Rapids (x86_64, AVX-512, clang 19.1.7), plain `--meth` output
at `82b6ab82b` was byte-identical to #789 at `b8673682b`. Those historical observations do not
exclude differences at other tied loci and are not a fresh validation of the current revision.

Since [#800](https://github.com/fg-labs/bwa-mem3/pull/800), `aln --meth --known-snvs` can cap
ALT-window discovery using a verified upper bound from the main-search probe. With small `-m`,
the shorter search can complete where #799 exhausted its work limit, changing `MAPQ`,
completeness-dependent `X0`/`X1`/`XA`, and downstream pairing, rescue or known-SNV twin output.
Reported NEON chr22 EM-seq comparisons with 51,888 sites (host and compiler not recorded for
these runs) found 13 of 40,000 150-base pairs changed at `-m 20000`, and about 5,300 reads from
those pairs at `-m 2000`. The listed comparisons
at default `-m` (2,000,000) and `-m 200000` were identical to #799 apart from `@PG`. These runs
predate `--meth-mapq` (their `MAPQ` is what `--meth-mapq scoring` gives now) and the
conversion-blind default. These are historical observations on the tested configurations, not
a guarantee for other inputs or fresh validation of this documentation change.
A fresh comparison of the restacked #800 against #799 on 1 million hg38 Twist EM-seq pairs (48,000
HG002 SNV sites; Sapphire Rapids x86_64 at AVX-512 and forced AVX2, and Graviton4 aarch64 NEON;
clang 19.1.7) found byte-identical records at the default `-m` with and without `--known-snvs`
(paired and single-end, EM-seq and 5-base, `--meth-mapq` conversion-blind and scoring). At
`-m 2000`, 85,883 of 2,000,000 records changed, on every tier alike: 48,752 records that were
incomplete (`MAPQ` 0, no `X0`) became complete and 13 went the other way.

Since [#815](https://github.com/fg-labs/bwa-mem3/pull/815), plain `aln --known-snvs` without
`--meth` applies the user's cuts to the ALT-window search (without the top-2 ceiling under a
positive `-e`) and searches again when those cuts could omit retained hits. Compared with its parent, [#801](https://github.com/fg-labs/bwa-mem3/pull/801),
a repeat read's `X0`/`X1`, its primary alignment (position, strand, `CIGAR` and alignment tags),
`XT`, `MAPQ` and the `XV` twin fields can change; paired-end pairing and ALT-aware mate rescue
use the changed hits, so a mate's fields and flags can change too. Measured before #815 was
rebased onto #801, against its parent then (r7i.4xlarge, Sapphire Rapids, x86-64, AVX-512 with
AVX2 spot checks, clang 19, paired end, `-t 16`): on 1M-pair 5-base and EM-seq slices (hg19) with
a real 48,000-site list and a dense 256,000-site list, 0.008%-0.26% of records differed, almost
all a repeat read's `X0` or `X1` one higher (a site-crediting locus the merge now counts where the
uncut window search had exceeded the 256-locus cap and kept the stock record); 4-7
placements per dense-list run moved to the ALT-credited unique locus, and up to 39 `MAPQ`s
dropped on 5-base with the dense list. On a 5M-pair HG00096 WGS slice (hg38) with 2.17M sites, 76
of 9.98M records differed, none in placement. Output did not depend on the SIMD tier, and
without `--known-snvs` it was identical. These are historical observations, not new runtime
validation of this documentation change.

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
| `MD:Z` | emitted (`--md none` drops it) | emitted (`--md none` refused) | present | emitted (`--md none` refused) | present |

**The two upstreams disagree with each other on half of this table, which is why `--compat`
takes a *target* rather than being a boolean.** `MQ:i` is not a bwa-mem3 invention — bwa
emits it too ([lh3/bwa#330](https://github.com/lh3/bwa/pull/330), merged 2022-03-06);
bwa-mem2 lacks it only because it forked at 0.7.17, before that landed. Likewise **bwa emits
a default `@HD`** ([lh3/bwa#336](https://github.com/lh3/bwa/pull/336), merged 2022-03-06,
shipped in 0.7.18 as `6b18630`) and bwa-mem2 does not, for the same reason. Only `HN:i`
and the sidecar are genuinely bwa-mem3-only, and both targets drop them; every other row is
the fork point showing through, `-u` included: bwa added it in 0.7.18, so `--compat=bwa-mem2`
refuses it unless `--compat-allow-divergent` is passed
([#690](https://github.com/fg-labs/bwa-mem3/pull/690)). `bwa-mem` is pinned at **0.7.19** for exactly this reason — a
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

`--compat=<target>` reproduces its target's output, records and header alike (`@PG` excluded). Almost all of
that is output shaping — the targets differ from each other and from the default only in
tags and header — except on the records where the two upstreams themselves emit different
alignments. bwa-mem2 advertises output identical to bwa, and two such records are known,
both places where its port is not faithful. On each, `--compat=bwa-mem` reproduces bwa,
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
  `--extend-tie-frac`, `--rescue-kmer`, `--supp-rep-hard-cap`, `--seed-order`,
  `--chunk-cap`, `--tie-break name` and `--alt-project` each change alignments or MAPQ in a way no upstream can
  express, so they cannot coexist with a byte-identity target. **`--compat-allow-divergent`** downgrades this (and the
  `--proper-pair-from-emitted` case above) to a warning for a user who knowingly wants the target's
  output conventions with a bwa-mem3 lever engaged; the output is then not byte-identical. It does
  not relax `--fast` or `--meth`, which are category errors rather than divergences.
- **`--compat` refuses `--md none`** ([#754](https://github.com/fg-labs/bwa-mem3/pull/754)) — it moves no alignment, but both targets always write
  `MD:Z`, so the stream cannot match them. `--compat-allow-divergent` relaxes it like the levers
  above. `--md short` needs no refusal: it differs from `full` only under `--meth`, which
  `--compat` always refuses.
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
MAPQ of a rescued mate can change. Under `--rescue-kmer` (and so `--fast`), the cap of a mate found by mate rescue re-aligns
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

## Degenerate numeric inputs (fail-fast, not silent)

Seven kinds of degenerate command line that upstream bwa/bwa-mem2 accept but then mishandle
are now rejected at parse; for the first two the underlying divides are also guarded defensively
([#460](https://github.com/fg-labs/bwa-mem3/pull/460)).
All seven change behavior **only** on these degenerate inputs (one exception in the scoring item, noted there); all valid inputs are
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
- **x86 mate-rescue score of a `-` query base independent of SIMD grouping ([#636](https://github.com/fg-labs/bwa-mem3/pull/636), all targets including both `--compat` targets).** A FASTQ `-` reaches the mate-rescue kernels as code 5 in a forward-oriented mate, and the AVX2 and AVX-512BW 8-bit kernels used 5 as their query pad too. Since they test for the pad only from the first column any lane of the group pads at ([#324](https://github.com/fg-labs/bwa-mem3/pull/324)), a `-` was table-scored or scored as pad depending on the other rescue jobs in its lane group, so its record could change with input order, batch boundaries, `-t` without `-K`, and the x86 tier; the AVX-512BW 16-bit table also scored a `-` as 0 where the other tiers score `w_ambig`. The x86 kernels now use a pad code no query byte can take, so a `-` scores as it already did on NEON, whatever it is batched with. The changed path is limited to x86 forward-oriented rescued mates containing `-`; for every other input the `kswv` results are byte-identical by construction. Once [#639](https://github.com/fg-labs/bwa-mem3/pull/639) reads a `-` as `N` everywhere, no query byte reaches these kernels as 5 and this entry changes no output: it stays as hardening. bwa-mem2 v2.2.1 tests for the pad on every column and so always scores a `-` as pad on x86, which bwa-mem3 did not reproduce before either. See [Correctness fixes](correctness.md).
- **A read base `-` is scored as `N` ([#639](https://github.com/fg-labs/bwa-mem3/pull/639), all targets including both `--compat` targets).** bwa and bwa-mem2 encode a read `-` as a code `5` that no scoring-matrix row defines, so the scalar paths read the next matrix row (`-B` against `A/C/G`, `-1` against `T`, past the matrix against `N`), the vector kernels scored it by tier and width (`w_ambig` or `w_mismatch`), bwa-mem2's x86 8-bit mate rescue scored it as query padding, and both print a NUL byte in SEQ. bwa-mem3 encodes it as `N` (`4`) everywhere, so it is scored and printed as `N` at every tier. Only reads containing a `-` change directly, and input with no `-` is byte-identical; in paired-end input, other pairs in the same batch can change only indirectly, through the batch's insert-size estimate (`mem_pestat`, fixed by `-I`). Sequencer FASTQ does not contain a `-`, and no record with a `-` was byte-identical to either upstream before (bwa-mem3 already printed `N` in SEQ). See [Correctness → A read base `-` is scored as `N`](correctness.md#a-read-base---is-scored-as-n-pr-639).
- **`--meth` pairing of a negative-score end on aarch64 ([#659](https://github.com/fg-labs/bwa-mem3/pull/659), `--meth` only).** Under `--meth` a region can score below zero, and `mem_pair` read its packed score back zero-extended, so the pair score's `int` conversion overflowed: x86 builds never paired such a candidate, while aarch64 builds paired it at `MAPQ` 191/209 with no `AS`. All targets now score it as x86 did. bwa and bwa-mem2 have no `--meth`, and without it no region scores below zero, so this changes no record that either upstream could emit; x86 `--meth` output is byte-identical. See [Correctness → `--meth` pair with a negative-score end on aarch64](correctness.md#--meth-pair-with-a-negative-score-end-on-aarch64-pr-659). Separately, [#743](https://github.com/fg-labs/bwa-mem3/pull/743) defines the finite nonnegative pair-score boundary: scores above `INT32_MAX` now saturate at that limit before integer conversion; the unpaired alternative and MAPQ margins use wide arithmetic. This defines previously undefined high-score behavior, in both ordinary and `--meth` pairing, rather than claiming equivalence at that boundary. Because the pair score saturates while the unpaired alternative stays wide, saturation can conservatively lose proper-pair status: two ends scoring 1.1 billion each at the mean insert size with the default unpaired penalty are preferred unpaired. This policy does not preserve unbounded pair ordering at the overflow boundary. The shared single-end MAPQ calculation also widens the length-times-match product and bounds its default-model integer conversion; multiplicity corrections still precede final clipping. Paired tandem-repeat MAPQ caps are floored at zero when a competitor score exceeds the selected alignment's score, matching the single-end path instead of emitting a negative MAPQ. Other in-range pair-score/MAPQ rounding and negative/non-finite candidate handling are unchanged.
- **Seeding correctness fixes ([#55](https://github.com/fg-labs/bwa-mem3/pull/55), [#73](https://github.com/fg-labs/bwa-mem3/pull/73), [#100](https://github.com/fg-labs/bwa-mem3/pull/100)).** These fix buffer sizing and a prefetch-mask precedence bug. They change alignments only where the old bug actually triggered (e.g. reads longer than 151 bp for [#55](https://github.com/fg-labs/bwa-mem3/pull/55); [#73](https://github.com/fg-labs/bwa-mem3/pull/73) is a prefetch hint with no semantic change).
- **Opt-in MAPQ rescoring ([#56](https://github.com/fg-labs/bwa-mem3/pull/56), [#101](https://github.com/fg-labs/bwa-mem3/pull/101), [#118](https://github.com/fg-labs/bwa-mem3/pull/118), default-off).** `--supp-rep-hard-cap INT` forces MAPQ=0 on supplementary alignments anchored in repetitive seeds. With no flag the output is unchanged; [#101](https://github.com/fg-labs/bwa-mem3/pull/101) makes the flag actually take effect (it shipped as a silent no-op before), and [#118](https://github.com/fg-labs/bwa-mem3/pull/118) is its regression test. See [Features → `--supp-rep-hard-cap`](features.md).
- **Input-order-independent tie-breaks ([#767](https://github.com/fg-labs/bwa-mem3/pull/767), opt-in via `--tie-break name`, default-off).** bwa and bwa-mem2 seed the equal-score tie-breaks (which equal-score region is primary, which equally good pairing is emitted) from the read's position in the input; the default `--tie-break index` does the same and is byte-identical. `--tie-break name` seeds them from a hash of the read name, so the choice no longer depends on input order, subsetting or sharding (paired-end also needs `-I`). Scores are unchanged, but on reads and pairs with tied alignments the chosen placement, and with it a mate's `AS`, MAPQ and proper-pair flag, a split read's primary segment and supplementary MAPQ cap, or whether a supplementary is emitted, can differ from upstream's. `--compat` refuses it (`--compat-allow-divergent` overrides).
- **ALT projection ([#775](https://github.com/fg-labs/bwa-mem3/pull/775), opt-in via `--alt-project`, default-off).** Default output is unchanged by construction: with the flag off `opt->alt_lift` is NULL, so `mem_alt_project` is never called, and the per-region `is_alt` stamp it relies on only moves ahead of the paired-end shrink of the region array, which copies regions without reading `is_alt`. With the flag and an ALT-aware index, alignments to ALT contigs are lifted onto the primary assembly through the `.alt` CIGAR before primary marking, pairing and MAPQ, and one hit is kept at each locus. A read can therefore be placed, paired and given a MAPQ that neither upstream would produce. A lifted read is written on the primary assembly with CIGAR, `NM` and `MD` from its alignment there, while `AS` stays the ALT score that placed it (so `AS` can exceed what the CIGAR implies). A dropped lifted hit takes with it what ALT-aware mapping would write for the ALT hit (the `pa:f:` tag, its `XA` entry, and any supplementary ALT record with the `SA:Z` tag pointing to it), and `XA` and `HN` on the remaining record can change. Hits the lift cannot describe stay on the ALT contig under `--alt-project keep-alt`; `--alt-project primary` drops them before primary marking, so no `@SQ` line, RNAME, RNEXT, `SA` or `XA` in its output names an ALT contig (only the provenance tags `XL:Z` and `OA:Z` do), and a read left with no hit is unmapped with `OA:Z`. `--compat` refuses it (`--compat-allow-divergent` overrides). See [CLI → mem `--alt-project`](../cli/mem.md#--alt-project-mode--let-alt-haplotypes-decide-placement) for which hits are lifted and which are kept.
- **Tie-break determinism ([#123](https://github.com/fg-labs/bwa-mem3/pull/123), reverted on the default path in 0.7.1).** `#123`'s strict total order + pdqsort at the dedup-patch sort sites reordered equal-scoring ties relative to bwa-mem2's partial-order outcome. As of 0.7.1 the default path restores bwa-mem2's comparator + introsort outcome ([#257](https://github.com/fg-labs/bwa-mem3/pull/257)) and recovers pdqsort's speed only on tie-free inputs ([#261](https://github.com/fg-labs/bwa-mem3/pull/261)); `#123`'s behavior now lives behind `--fast`, where it remains **not** byte-identical.
- **Score-gated chain-extension cap and its `MAPQ` seed ([#269](https://github.com/fg-labs/bwa-mem3/pull/269), default on under `--fast`).** Two coupled opt-in levers. `--extend-tie-frac` (with `--extend-tie-floor`) extends a chain to banded-SW only when its weight is within a fraction of the best chain's, so a non-competitive tail chain that the default would have scored is **removed before extension** — which can drop a candidate secondary and move `XS`/secondary/`MAPQ`. `--extend-csub` then feeds the best pruned chain's weight back in as a competitor-score estimate so the pruning does not *inflate* `MAPQ`; this changes emitted `MAPQ` on **both** the scalar single-end path (`mem_approx_mapq_se`) and the batched paired-end pairing path (`mem_capped_pair_subo`). All three options (`--extend-tie-frac`, `--extend-tie-floor`, `--extend-csub`) are off by default, and with them off the gate is a no-op: the alignment records are md5-identical to the baseline build — verified over a 197k-pair panel slice (404,199 records) on both the default path and `--fast` with the gate off, `@PG` and the additive `MQ:i`/`HN:i` tags excluded as elsewhere on this page. `--fast` folds them in — in both non-meth and `--meth` mode — at `--extend-tie-frac 0.95 --extend-tie-floor 1` with `--extend-csub` forced on, where the combination is **not** byte-identical by design. On truth-graded simulations (WGS, exome, panel-targets, and methylation) the gate is placement-neutral — worst-case −0.007 pp correct-placement delta vs the uncapped baseline; the movement is `MAPQ` recalibration (`csub`) and low-confidence secondaries, with the `MAPQ`-error-rate measurements taken on an AWS c6a.4xlarge host (AMD EPYC Milan, x86_64, AVX2 tier). Read those figures as scoped to those workloads and that host/tier, not a guarantee across all inputs and architectures. See [Features → `--extend-tie-frac`](features.md) and [modes → `--fast`](modes.md).
- **Mate-concordant chain cap with `-I` on a sliced first batch ([#768](https://github.com/fg-labs/bwa-mem3/pull/768), `--fast` or `--max-extend-chains` with bare `--extend-mate-concordant`, only with `-I`).** The auto mate-concordant window is the proper-pair insert high bound, which `-I` supplies up front. The whole-batch align path published that bound before aligning, but the cohort-sliced path did not, so a first batch read in slices (the default) was capped with the 1000 bp fallback window until the pair step published `-I`'s bound. Releases before this fix could therefore give different records for the same `--fast -I` run with and without slicing (`--cohort-slices 0`). Both paths now publish `-I`'s bound before aligning (`mem_publish_fixed_insert_high`), which removes this source of difference between sliced and unsliced runs; unsliced output is unchanged. Measured on 115,144 human read pairs drawn from segmental-duplication and low-mappability regions, aligned to GRCh38 (no-alt, with decoys) with `--fast -I 413.56,170.91,1230,1` (a 1230 bp insert high bound, which sits above the 1000 bp fallback, so the two windows differ) and default batching (Apple M-series, NEON tier, Apple clang 21): before the fix, slicing changed 377 records; after it, sliced and unsliced output were identical on that data set. Read this as scoped to that data set and host/tier and to the regression fixture below, not as a guarantee that sliced and unsliced output match for every input. Without `-I` the window still uses the fallback until the first successful FR insert-size estimate, as before: a batch with too few unique FR pairs fails its estimate and publishes no bound, so the fallback can persist past the first batch, and a later failed estimate keeps the previous bound. The default path has no chain cap and is unaffected. `test/regression/fixed_insert_slice_identity.sh` checks the sliced and unsliced outputs on a fixture where the window size changes the output. See [`mem` → `--extend-mate-concordant`](../cli/mem.md).
- **Signed-`char` nt4-encoding hardening (`bntseq.cpp`, `bwamem.cpp`; [#456](https://github.com/fg-labs/bwa-mem3/pull/456)).** The nt4 re-encoding of sequence bytes indexed `nst_nt4_table` / compared against the encoded range using a plain `char`. On signed-`char` platforms (x86) a byte `>= 0x80` is negative, so it passed the `< 4`/`< 5` guard and was stored verbatim (and `add1` indexed the 256-entry table at a negative offset — an out-of-bounds read), feeding an out-of-range value to the scoring matrix. Casting the guard operand to `unsigned char` routes such a byte through the table to `N` (code 4). This affects **only** reads or references containing bytes `>= 0x80` (i.e. non-ACGTN, corrupt/adversarial input); all ACGTN and pre-encoded input is unchanged. On unsigned-`char` platforms (ARM) `char` was already unsigned and no byte reached the buggy branch, so there is no change there — the fix makes x86 match the behavior ARM already had, **removing** a per-architecture divergence rather than adding one. Equivalence on valid input here is **by construction, not a measured concordance claim**: the stored value differs from the pre-fix code *only* for input bytes `>= 0x80`, which ACGTN and pre-encoded input never contain, so every real read is unchanged independent of workload, host, architecture, or SIMD tier — there is nothing per-fixture to attribute. This entry therefore asserts **no** SAM byte-identity result, and in particular says nothing about the header block; it is a statement about the *alignment-record* bytes for the reads the re-encoding touches. The signed-`char` bug could fire only on x86; ARM was already correct, so no fixture exercises a change on it.
- **All chains dropped by the weight filter ([#310](https://github.com/fg-labs/bwa-mem3/issues/310), default fixed in [#489](https://github.com/fg-labs/bwa-mem3/pull/489)).** When `-W` or a long-read preset makes the weight filter drop every chain for a read, bwa-mem2 aligns the read from the chain it just rejected, through a count its seqid-range bookkeeping rebuilds for the emptied array; bwa leaves the read unmapped. The default now follows bwa; `--compat=bwa-mem2` reproduces bwa-mem2. Unreachable at default settings, since `min_chain_weight` defaults to 0.
- **Suffix-array sentinel offset in the prefetch lookup ([#469](https://github.com/fg-labs/bwa-mem3/pull/469)).** The software-pipelined SA lookup (`get_sa_entries_prefetch` → `call_one_step`) dropped the accumulated LF-walk offset when the walk reached the sentinel (`$`) row: it set the coordinate to `0` instead of `offset`, so any hit whose SA walk reaches the sentinel before a sampled row was reported up to `offset` bases too far left. This affects only hits within the first few bases of the *concatenated* reference. The straight-line sibling `get_sa_entry_compressed` already returns `offset` here, and so does lh3/bwa's `bwt_sa` (it accounts for the walk even at row 0 — `bwt_invPsi` returns 0 at the primary and `bwt->sa[0] = -1` compensates); bwa-mem2 introduced this drop in its SA rewrite and bwa-mem3 inherited it, so the fix **diverges from bwa-mem2** on those hits while converging bwa-mem3's prefetch path onto both its own scalar accessor and lh3/bwa. `--compat=bwa-mem2` keeps bwa-mem2's dropped offset (`compat_target_t::sa_sentinel_drop_offset`), because reproducing bwa-mem2 v2.2.1's records is that target's contract and this is one of its alignments, exactly as the #310 exception above records bwa-mem2's resurrected chain; the default and `--compat=bwa-mem` report the correct coordinate. Latent on every measured cell (chr22 400 k `-t1`/`-t8`, WGS 2 M, `--meth` 92 k all byte-identical, measured on Apple Silicon — arm64, macOS, NEON tier; the SA lookup is a scalar pointer-walk with no SIMD-tier dependence, so the result is tier-independent) because a real read almost never maps to the first bases of the assembly (hg38 opens with long `N` runs); it is reachable on small or custom references — viral, amplicon, bacterial, and test fixtures — where contig 0 is immediately mappable. A fails-before/passes-after regression sweeps every SA row of a phix index, asserting the prefetch pipeline agrees with `get_sa_entry_compressed` (`test/sa_lookup_sentinel_parity_test.cpp`).
- **Banded-SW `qlen` band-clamp overflow fix ([#468](https://github.com/fg-labs/bwa-mem3/pull/468)).** The batch SW wrappers (`smithWatermanBatchWrapper{8,16}`) pre-scaled the per-lane clamp reach as `len2 * max_sc` into a narrow `uint8_t` (8-bit tiers) / `uint16_t` (16-bit tiers) slot, which wraps once the product exceeds 255 / 65535. `max_sc` is the largest scoring-matrix entry, which for any standard matrix is the match reward `A` — the mismatch and ambiguous entries are stored negative — so the overflow trigger is `len2 * A` crossing the slot ceiling and does **not** depend on `-B`. A wrapped reach makes the vector band **narrower** than `scalarBandedSWA` computes (which uses native `int`), so the extension can miss an off-diagonal optimum the scalar reference finds. The fix carries the reach in a wide `int32_t` slot, matching the scalar band formula exactly; bwa-mem2 inherits the same narrow-slot overflow, so this diverges from bwa-mem2 on the affected reads while converging bwa-mem3's vector tiers onto its own scalar reference. **The reachable case is the 16-bit tier only:** on the 8-bit tier the production routing envelope (`bsw8_envelope_ok`) admits a pair only when `len2 * A` is already below 255 (and only when the seed score `h0 >= 0`: a negative `h0`, which only `--meth` produces, routes to the 16-bit tier when `h0 + min(len1, len2) * A` is non-negative and below the 16-bit length bound, and to the scalar tier otherwise), so the narrow `uint8_t` slot never overflows on a routed pair and the 8-bit widening is **defensive** (no shipped-output change); the divergence is confined to the 16-bit tier with a long query segment at non-default `-A ≥ 3` (`len2 * A > 65535` — e.g. `len2 ≳ 21846 bp` at `-A3`) carrying an off-diagonal indel. (`-A2` cannot reach it: the ref-window length guard caps `len2 ≤ 32767`, so `len2 * 2 ≤ 65534` never overflows the `uint16_t` slot.) Latent on near-diagonal input regardless of tier (a wider band cannot change a near-diagonal optimum), so on normal read lengths the fix is byte-identical. A full-field kernel byte-identity gate — every result field per pair for both the extension (`score`/`tle`/`gtle`/`qle`/`gscore`/`max_off`) and mate-rescue (`score`/`te`/`qe`/`score2`/`te2`/`tb`/`qb`) kernels, 60,009 pairs per cell — recorded **zero** discordant pairs at query/reference lengths 100/150/250: at bwa's default `-A1` (and a 10%-ambiguous-base variant) and at non-default `-A3` on the forced 16-bit tier, with the batch composition held fixed across the A/B (fixed `-K` and `-t`, so both builds route identical lanes); measured on Apple Silicon (M2 Max, arm64, NEON tier). The whole-aligner byte-identity harness is likewise unchanged on chr22 / WGS / `--meth`, and the x86 SSE4.1 / AVX2 / AVX-512BW tiers are built and exercised on every CI run. Every result here is scoped to fixed batching. It moves only reads whose optimum needs a band wider than the wrapped value — reachable only in the 16-bit long-query `-A ≥ 3` case above, which the `test/unit/test_bandedswa_band_clamp.cpp` regression covers directly (it fails on the narrow-slot kernel and passes on the wide-slot fix).
- **Banded-SW 16-bit z-drop gap-extend weighting ([#471](https://github.com/fg-labs/bwa-mem3/pull/471)).** `scalarBandedSWA` gates its z-drop early-exit on `(max - m) - |drift| * e_{del|ins} > zdrop`, weighting the off-diagonal drift by the gap-extend penalty (the `* e_del` / `* e_ins` factors in its `else if (zdrop > 0)` block). The three 16-bit vector kernels (`smithWaterman{256,512,128}_16`, via the `ZSCORE16` macro) computed the direction-appropriate `insdel` penalty but dropped the multiply, testing `(max - m) - |drift|` instead. The 8-bit kernels and the scalar reference both apply the factor (the 8-bit kernels via a wide-int32 z-drop), so only the 16-bit tiers were affected. At the default `-E 1` the factor is 1, so this is a **no-op there and byte-identical**; it diverges only at non-default gap-extend (`-E > 1`) on reads whose optimal alignment goes off-diagonal (an indel) and drops in score near the z-drop horizon, where the under-weighted term z-dropped the vector extension earlier than the scalar — bwa-mem2's 16-bit kernel has the same omission, so the fix diverges from bwa-mem2 on those reads while converging bwa-mem3's 16-bit tier onto its own scalar reference. The fix forms `|drift| * e` in wide `int32` and narrows with a saturating pack, so the product cannot wrap `int16` (on saturation the residual drop is deeply negative and the z-drop cannot fire, which the scalar's native-int arithmetic also yields). Latent on the default-`-E` byte-identity harness: the isolated SW-kernel byte-identity gate compares every result field per aligned pair and recorded **zero discordant pairs** on the NEON 8-bit and 16-bit kernels for both the extension and mate-rescue paths — 60,009 pairs per mode at query/reference lengths 100/150/250, 10% ambiguous bases, and a pair count not divisible by the 16-lane width (so padded lanes are covered) — and the whole-aligner byte-identity check passes on chr22 `-t1`/`-t8` and `--meth`; measured on Apple Silicon (M2 Max, arm64, NEON tier). Default-`-E` extend throughput on the affected 16-bit tier is neutral (isolated-kernel A/B: +1.3% at length 250, inside the run-to-run noise floor bounded by the byte-identical 8-bit tier's own ±0.9–3.3% swing across the same A/B — no regression). The non-default-`-E` correctness is checked by a fails-before/passes-after differential unit test against `scalarBandedSWA` (`test/unit/test_bandedswa_zdrop_gate.cpp`), which runs on every CI SIMD tier (NEON, SSE4.1, AVX2, AVX-512BW), so each tier's kernel is exercised at `-E > 1` against the scalar oracle.
- **Banded-SW 16-bit x86 gap-open unsigned-subtract clamp ([#480](https://github.com/fg-labs/bwa-mem3/pull/480)).** The AVX2 (256-bit) and AVX-512BW (512-bit) 16-bit banded-extension cores (`MAIN_CODE16_CORE`) formed the gap-open term with `subs_epu16(m11, open)` — unsigned-saturating subtraction, correct only while `m11 ≥ 0`. But `m11 = h00 + sbt11` goes **negative** when a positive diagonal `H` meets a mismatch or ambiguous-base (`N`) penalty, and unsigned-saturating subtract then reads that negative value as a large unsigned, so the term stays negative and leaks a sub-zero `E`/`F` into the band's leading/trailing zero-scan. A stray `-1` there shifts `head`/`tail` and corrupts **`gtle`** (the target end coordinate) on a degenerate alignment where every chain is filtered below `h0`. The 128-bit core already used a signed `sub` + `max(., 0)` (an explicit zero floor) and was correct; the fix clamps `m11 ≥ 0` once up front and keeps the cheap `subs_epu16`, matching the scalar oracle's signed-sub-then-floor for one added op. bwa-mem2 inherits the same narrow unsigned-subtract in its 16-bit cores, so the fix **diverges from bwa-mem2** on the affected reads while converging bwa-mem3's wide x86 tiers onto its own scalar reference and 128-bit core. **The reachable case is the x86 16-bit tier only** (the 128-bit/`sse41` and NEON cores were already correct), confined to the degenerate all-chains-filtered case the parity harness surfaces (1 pair in 512 at the harness's input); it is latent — byte-identical — on all non-degenerate input. A kernel-level cross-tier byte-identity gate — emit the golden on the correct 128-bit (`sse41`) tier and check it on the fixed 256-bit (`avx2`) tier — recorded the fixed AVX2 path **byte-identical to the 128-bit path across 60,009 extension pairs** (query/reference lengths 100/150/250, 10% ambiguous bases, and a pair count not divisible by the 16-lane width so padded lanes are covered) on **every** result field, with the pair batch held fixed and identical across the two tiers — the same 60,009 pairs in the same order, so both tiers pack the same lanes and the same padding (the isolated-kernel analog of pinning `-K`, since no aligner batching is involved in a kernel-only gate); measured on an AWS c6a.4xlarge host (AMD EPYC Milan / Zen3, x86_64, AVX2 tier), clang-19, with the unit suite passing (287/287) on that tier. The AVX-512BW 512-bit core carries the **identical source fix** but was not separately hardware byte-identity-validated (the repro host was AVX2-only); it is built and exercised against the scalar oracle on every CI AVX-512BW run by the differential parity case this PR adds (`test/unit/test_bandedswa_asym.cpp`, an all-fields + ambiguous-`N` comparison against `scalarBandedSWA`, with a tier-exposure sentinel so the cross-tier coverage is explicit). This entry asserts a **kernel-level** byte-identity result and a per-architecture correctness convergence; it makes **no** whole-aligner x86 SAM byte-identity claim for this fix, and says nothing about the header block. Throughput is a **separate** isolated-kernel measurement, kept distinct from the byte-identity gate above: run in isolation, the 16-bit extension kernel costs about **−4 to −5%** from the added clamp op — 250 bp query −5.2%, 1000 bp query −4.3% vs the blessed base — measured with a standalone single-kernel throughput benchmark on the same AWS c6a.4xlarge host (AMD EPYC Milan / Zen3, x86_64, AVX2 tier), clang-19. Being a single-kernel figure, it has no aligner thread count or batch size to report; the 8-bit path and short-read alignment are untouched.
- **`--rescue-kmer=16` anchor-table empty marker ([#631](https://github.com/fg-labs/bwa-mem3/pull/631), opt-in only).** At K=16 the anchor scan's empty-slot marker was also the all-T k-mer's code, so an all-T k-mer in the mate or the window could vote with a position left by an earlier read on the same thread, making the rescue narrowing and `--rescue-skip` decisions depend on thread count and batch composition; the marker now lies outside the code space. Output changes only under `--rescue-kmer=16`, on mates or windows containing an all-T 16-mer (under `--meth`, a 16-base C/T run on the OT strand or G/A run on the OB strand); K=1..15, the default (off) and bare `--rescue-kmer` (K=6) are byte-identical.
- **A NUL byte in a read's quality string is written out ([#865](https://github.com/fg-labs/bwa-mem3/pull/865), SAM text output only).** bwa-mem3 writes each SAM text record by its recorded length; bwa and bwa-mem2 write it with `fputs`, which stops at the first NUL byte. The FASTQ reader does not reject a quality byte below `!`, and the record carries the read's QUAL bytes as read, so for a read whose raw QUAL holds a NUL byte, bwa-mem2 drops the rest of that record from the NUL on, its newline included (the next record then continues that line), while bwa-mem3 writes the whole record, the NUL byte included. Both are invalid SAM. Only such records differ: a NUL in SEQ is written as a base code either way, and BAM output and `--meth` output (both written through htslib) are unaffected.

- **Lazy rescue `score2` at zero insertion gap open ([#868](https://github.com/fg-labs/bwa-mem3/pull/868)).** At `-O x,0`, non-`--meth` paired-end runs now keep lazy rescue `score2` off: banded rescue parents compute `score2` eagerly, as with `BWA3_RESCUE_LAZY=0`. The scalar `ksw_align2` forward pass used to complete pending `score2` can miss stripe-crossing insertions at this scoring. If its best score or endpoint differs from the banded result, the lazy cross-check aborts; if only `score2` differs, it can silently change `csub` and hence MAPQ and `XS:i`. The gate prevents those aborts and corrects those fields to the eager result. Only zero insertion gap open changes path; default scoring is unchanged. The kernels themselves and other `ksw_align2` callers are unchanged, so this does not claim general equivalence to scalar scoring at `-O x,0` (the underlying kernel defect is tracked in [#867](https://github.com/fg-labs/bwa-mem3/issues/867)).

- **Mate rescue on windows longer than 32767 rows ([#810](https://github.com/fg-labs/bwa-mem3/issues/810), all targets including both `--compat` targets).** The batched rescue kernels took a lane group's row count, its longest window, as a signed 16-bit integer, so a group holding a window longer than 32767 rows ran a negative row count (no rows) or a truncated one (no hits past it), and the group's rescues came back empty or short; and each job's `score2` exclusion zone was kept in 16 bits, so on a window of at most 32767 rows whose best hit ended near row 32767 a hit inside the zone could be reported as `score2` (`XS:i`, `MAPQ`). A window whose row count plus the mate's length exceeds 32768 runs the scalar `ksw_align2` instead, as bwa does (bwa-mem2 v2.2.1 does too except on AVX-512BW, where it uses the same kernel), with no pruning or banding, so it costs scalar Smith-Waterman time. At an insertion gap open of 0 (`-O x,0`) those windows get `ksw_align2`'s scores, as in bwa ([#867](https://github.com/fg-labs/bwa-mem3/issues/867)). Output changes only in runs that have a rescue window that long, that is when the proper-pair insert-size range plus twice the read length passes 32768 (a range of about 32.5 kb for 2x150 reads, less for longer reads). In such a run the long windows' rescues change, and so can the rescue of a shorter window that shared a lane group with one: the group used to come back empty or truncated, and the shorter window now gets the alignment it lost. There the output matches bwa 0.7.17 (`--compat=bwa-mem2`) and bwa 0.7.19 (`--compat=bwa-mem`); a long window no longer joins a lane group, so neither its rescue nor that of a shorter window that would have shared its group depends on `-t`. Measured on the reporter's 775,000-pair interleaved file (hg19, RF proper-pair bound 34 kb) at `-t 10`, clang 19, on Apple M1 Max (NEON); an earlier form of the fix that routed on the row limit alone, which differs only on windows within one read length of 32767 rows, also matched bwa 0.7.17 there on AMD EPYC 7R13 (AVX2) and Intel Xeon 8488C (AVX-512BW). A run with no window that long is byte-identical by construction. See [Correctness fixes](correctness.md#mate-rescue-lost-hits-in-a-lane-group-with-a-window-longer-than-32767-rows-810).

(The resolve→order→chain seeding refactor that backs `--seed-order` is byte-identical in its default `off` mode; it is described in the dedicated section below rather than listed here, since only its non-`off` modes are divergent.)

(The `ksw_global2` global-alignment kernel — banded Gotoh with CIGAR traceback — gained per-architecture anti-diagonal (wavefront) SIMD implementations ([#418](https://github.com/fg-labs/bwa-mem3/pull/418)) for NEON, AVX2, and AVX-512, selected per tier. Each tier carries an int32 kernel plus a narrower int16 kernel with twice the lanes; the int16 kernel runs only where a runtime overflow-safety check proves the whole score range fits int16, and falls back to the int32 kernel or scalar otherwise. All of them are **byte-identical** to the scalar reference: same score, same `n_cigar`, and every CIGAR op — the narrower type is a speed choice, never a semantic one. This is unlike the divergent `kswv` mate-rescue kernel fixes above — the wavefront kernel changes *how* the alignment is computed, never *what* it emits, so it is **not** a divergence and preserves every equivalence claim on this page. It is noted here only so an audit of the SW-kernel files finds the byte-identity trail. The invariant is backed by a written proof (a comment atop `src/ksw_global2_wave.h`), a differential unit test against the scalar path (`test/unit/test_ksw_global2_wave.cpp`, run on every CI tier, exercising both the int16 and int32 kernels), and whole-aligner record-level parity in the CI byte-identity harness. That harness compares `mem` output record-by-record between the scalar and SIMD builds, at a fixed batch size (`-K`, per the *Batch size, `-t`, and why comparisons need `-K`* section below), over its WGS, single-end, and bisulfite read sets at each runtime SIMD tier it exercises (AVX-512BW, AVX2, NEON), and reports zero discordant records on those runs. Those runs were measured on Intel Sapphire Rapids (x86_64) for the AVX-512BW and AVX2 tiers and AWS Graviton4 (arm64) for the NEON tier, built with clang-19. The parity claim is scoped to those measured workloads, tiers, hosts, and batch setting — it is the harness's observation on this input, not an unbounded guarantee.)

### Methylation ALT projection

Introduced in [#860](https://github.com/fg-labs/bwa-mem3/pull/860).

The opt-in `--meth --alt-project {primary|keep-alt}` combination deliberately
extends the ordinary projection contract. Without `--alt-project`, the existing
methylation path is unchanged except for the long ALT name flagging below. With it, ALT source scores can select a different
primary locus, and target CIGAR, `NM`, literal `MD` and `XM` are regenerated
against the primary reference under the final hypothesis; `AS`/`XS` remain
source-earned. `XR` retains input conversion, `XG` follows the final hypothesis,
and `XL`/`OA` preserve source names even when `primary` omits ALT dictionary
entries. See the [CLI contract](../cli/mem.md#methylation-alt-projection) and
[tag contract](../methylation/tags.md#tags-after-alt-projection).

One change reaches runs without `--alt-project`. Loading `.alt` now matches
contig names up to the 8192-character limit of `.ann` names, so every contig an
index can carry can be flagged ALT, and the flags agree with the contigs the
`--alt-project` lift table reads from the same file. The reader used to stop at
1023 characters and silently left a longer-named contig unflagged. Neither
upstream produces output to compare with there: bwa exits with an error on a
name that long, and bwa-mem2 writes past its 1024-byte name buffer. An ALT contig
whose name is 1024 characters or longer is therefore now loaded as ALT in every
run, ordinary or `--meth`, with or without projection. Unless `-j` clears the
flags, its hits are treated as ALT hits in primary selection and MAPQ, and an
`@SQ` line the aligner generates for it carries `AH:*`. In ordinary output an
`@SQ` line taken from `-H` or an index header sidecar is written as supplied.
Under `--meth` the writer always generates its `@SQ` lines from the original
reference, adds `AH:*` on ALT contigs, and copies only `M5`, `UR`, `AS` and
`SP` from a sidecar line whose `SN` and `LN` match, so a sidecar's own `AH` is
not carried over. `--alt-project primary` writes no `@SQ` line for an ALT
contig. Output for indexes whose ALT contig names are shorter than 1024
characters is unchanged by construction, on every host and SIMD tier: the
length of the name buffer is the only change to the reader, and it is not
reached by a shorter name.

The flags are set when the index is loaded from disk, so an ordinary run on an
index staged in shared memory keeps the flags of the build that staged it, like
the rest of the staged index (there is no staleness check). A `--meth` run reads
the ALT flags it uses for chaining, primary selection, MAPQ and `--alt-project`
from the original reference's `.ann` and `.alt` on disk on every run, so staging
does not affect them there. No release from before this change stages a segment
this build attaches: the segment versions differ, so the index is loaded from
disk. An ordinary run on a segment staged by an unreleased build from before
this change needs the segment dropped and restaged only if the index has such a
name. `bwa-mem3 shm -d` drops **every** staged index, not just that one, so
restage each index later runs need; see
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
- **Pass `-K` to both sides** if you want the comparison to be independent of `-t` altogether. `-K` pins the batch target for reproducible partitioning, is never capped, and is the reason it exists in all three tools. (It is a target, not a hard delivered-base limit — the reader finishes the record it is on — but all three tools round it the same way, so the partition matches.) Within a batch, bwa-mem3 also cuts the last part of each multi-threaded pass into smaller work items whose boundaries depend on `-t` ([Performance → Thread idle tail](performance.md#thread-idle-tail-pr-590)), so which reads share a SIMD lane group changes with `-t` even at a fixed `-K`. That does not change bwa-mem3's output: each pair's banded-extension result is independent of its lane group ([#565](https://github.com/fg-labs/bwa-mem3/pull/565)), each batched `kswv` mate-rescue result is independent of its lane group, and each pair's 8-bit or 16-bit kernel is chosen from that pair alone. The scalar `ksw_align2` equivalence used by lazy `score2` is restricted to its admitted 8-bit, non-`--meth` scoring with a positive insertion gap open; it does not hold at `-O x,0` (see [#868](https://github.com/fg-labs/bwa-mem3/pull/868) above). So, by construction, bwa-mem3's records at a fixed `-K` do not depend on `-t`, by default and under both `--compat` targets. Measured, unsorted output at a fixed `-K` was identical at `-t 1`, `-t 7` and `-t 16` on a 5M-pair WES slice (hg38), default and `--compat=bwa-mem`, on AWS Graviton 4 (arm64, NEON tier) and AMD Zen 5 (x86-64, AVX-512BW tier), and `test/regression/thread_determinism.sh` checks `-t 1`, `-t 3` and `-t 4` over several batches in CI (see [Performance → Thread idle tail](performance.md#thread-idle-tail-pr-590)).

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
