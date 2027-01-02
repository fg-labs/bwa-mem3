# `--compat=TARGET` — byte-identical output for another aligner

Off by default. `--compat` shapes bwa-mem3's output to match another aligner's.
With `--compat=bwa-mem2` or `--compat=bwa-mem`, alignment records are
byte-identical to bwa-mem2 v2.2.1 or bwa 0.7.19 when both runs use the same `-t`
and `-K`. The `@PG` header line still differs, and records can differ in
[some cases](#compat-exceptions). `--compat` takes a required target:

| target | meaning |
|---|---|
| `bwa-mem2` (alias `mem2`) | match bwa-mem2 v2.2.1 |
| `bwa-mem` | match bwa 0.7.19 |
| `off` | bwa-mem3's native output — identical to omitting the flag |

```bash
bwa-mem3 mem --compat=bwa-mem2 -t 16 ref.fa R1.fq R2.fq > out.sam
bwa-mem3 mem --compat bwa-mem2 -t 16 ref.fa R1.fq R2.fq > out.sam   # same
bwa-mem3 mem --compat=bwa-mem  -t 16 ref.fa R1.fq R2.fq > out.sam
```

**`--compat` takes a target rather than being a boolean because the two
upstreams disagree with each other** on half of what it shapes. bwa gained a
default `@HD` ([lh3/bwa#336](https://github.com/lh3/bwa/pull/336), merged 2022-03-06,
shipped in 0.7.18 as `6b18630`) and the `MQ:i` tag
([lh3/bwa#330](https://github.com/lh3/bwa/pull/330), merged 2022-03-06) *after*
bwa-mem2 forked at 0.7.17, so matching one means emitting exactly what matching
the other means suppressing:

| | `off` (default) | `--compat=bwa-mem2` | `--compat=bwa-mem` |
|---|---|---|---|
| `MQ:i` mate MAPQ | emitted | **suppressed** | emitted |
| `HN:i` hit count | emitted | **suppressed** | **suppressed** |
| default `@HD` | emitted | **suppressed** | emitted |
| `.hdr`/`.dict` sidecar `@SQ` | honored | **ignored** | **ignored** |
| `@PG` | `ID:bwa-mem3` | `ID:bwa-mem3` | `ID:bwa-mem3` |
| all chains dropped by the weight filter (`-W`, `-x pacbio`/`pbref`/`ont2d`) | read unmapped | **read aligned** | read unmapped |

Only **`HN:i`** and the sidecar are genuinely bwa-mem3 inventions, which is why
both targets drop them. The rest is the fork point.

- **`HN:i`** (hit count) is emitted by neither upstream, so both targets
  suppress it.
- **The `<prefix>.hdr` / `<baseprefix>.dict` sidecar is not read** under either
  target, so `@SQ` is generated from the index as bare `SN`/`LN` (plus `AH:*` on
  ALT contigs, which both upstreams emit). The sidecar is a bwa-mem3-only
  feature — a port of [lh3/bwa#348](https://github.com/lh3/bwa/pull/348), which
  upstream closed unmerged — so its `M5`/`AS`/`UR`/`SP` have no counterpart to
  match.
- **`MQ:i` and the default `@HD`** are suppressed only under
  `--compat=bwa-mem2`. Under `--compat=bwa-mem` both are emitted, and the `@HD`
  string bwa-mem3 writes is byte-identical to bwa's (`bwa.c:426`), so no
  reshaping is needed. A user `@HD` from `-H` is honored under both.

**`bwa-mem` means bwa 0.7.19 specifically**, and the pin is load-bearing: a
0.7.17 target would be this row's opposite on `MQ:i` and `@HD` — and therefore
identical to `bwa-mem2` except for the `@PG` `ID`. If you are on bwa 0.7.17,
`--compat=bwa-mem2` is the target you want.

`--compat=<target>` reproduces its target's output — records and header alike,
`@PG` excluded. Each of `bwa-mem` and `bwa-mem2` tracks a specific pinned
upstream (see the bwa 0.7.19 pin above), and the raw diff holds for the same
invocation on both binaries, as the verification below shows. `off` is
bwa-mem3's own native output, not a pinned upstream. It exists so pipelines
validating bwa-mem3 against an upstream golden can diff raw output without a
post-processing step. The
equivalence is a *versioned behavioral target*, not an unconditional
byte-identity guarantee across hosts or SIMD tiers. It has exceptions, among
them an upstream mate-rescue bug at an insertion gap open of 0 that bwa-mem3
does not reproduce: see [Where `--compat` output differs from its
target](#compat-exceptions).

The correctness fixes marked "also under `--compat`" in the
[changes catalog](../whats-different/correctness.md#changes-catalog) apply
under both targets too, each on the input its row names. One concerns
ordinary input, interleaved [`-p`](mem.md#-p--smart-pairing) input that holds both
pairs and unpaired reads (see
[`-p` split a pair at a batch boundary](../whats-different/correctness.md#-p-split-a-pair-at-a-batch-boundary-after-an-unpaired-read-pr-971)).

Almost all of that is output shaping: the two targets differ from each other, and
from the default, only in tags and header, with two exceptions. One separates only
the default from both targets: on `-p` input that mixes pairs and unpaired reads,
the targets keep the upstreams' tie-breaks and the default
[does not](../whats-different/correctness.md#smartpe-template-ids). The other is
the records on which bwa and bwa-mem2 themselves emit different alignments. bwa-mem2
advertises output identical to bwa, and two such records are known — both places where its port is
not faithful — so on each of them `--compat=bwa-mem` reproduces bwa,
`--compat=bwa-mem2` reproduces bwa-mem2, and the default path takes bwa's answer,
the principled one: without `--compat`, bwa-mem3 is bwa-mem2 plus bug fixes (see
[Modes → Plain](../whats-different/modes.md)). A `--compat=bwa-mem2` that returned
bwa's alignment there would not be a weaker guarantee, it would be a false one.

The first of those records is the last row above. When the chain weight filter
drops *every* chain for a read, bwa reports zero survivors and the read goes out unmapped,
while bwa-mem2's seqid-range bookkeeping rebuilds a count of one for the
emptied array and aligns the read from the chain it just rejected
([#310](https://github.com/fg-labs/bwa-mem3/issues/310) for background;
modeled per target by [#374](https://github.com/fg-labs/bwa-mem3/pull/374), the
default fixed by [#489](https://github.com/fg-labs/bwa-mem3/pull/489)). The
default and `--compat=bwa-mem` leave the read unmapped; `--compat=bwa-mem2`
aligns it.

This is reachable only when `min_chain_weight > 0`, which is never the default:
`-W`, or the `-x pacbio`/`pbref`/`ont2d` presets. In practice `-x pacbio`
almost never reaches it — instrumenting the empty-array case over 500 real HiFi
reads at `-x pacbio` counted zero reads with every chain dropped, because real
long reads build chains far above the threshold. That is a deterministic count
of a code path firing, not a timed measurement, so it does not vary by host,
architecture, or SIMD tier; `pbref` and `ont2d` share the same chain-weight
mechanism but were not separately measured. A `-W` above the read length reaches
it on every read.

Verify it with:

```bash
# records
diff <(samtools view out.compat.bam) <(samtools view out.mem2.bam)
# header, @PG excluded on both sides (see below)
diff <(samtools view -H --no-PG out.compat.bam | grep -v '^@PG') \
     <(samtools view -H --no-PG out.mem2.bam   | grep -v '^@PG')
```

Notes and caveats:

- **`@PG` is still emitted, by design.** bwa-mem2 writes its own `@PG`, so
  suppressing ours would turn a *changed* line into a *missing* one — the diff is
  non-empty either way, and suppression would only cost the record of what
  actually produced the file. `@PG` is unmatchable by construction regardless:
  `CL:` embeds the invocation and its paths, so even two bwa-mem2 runs from
  different directories differ. Exclude `@PG` on both sides when comparing.
- **`-o -` is stdout under every target.** bwa 0.7.19 and bwa-mem2 write SAM
  given `-o -` to a file named `-`; bwa-mem3 writes it to stdout, `--compat`
  included ([#1010](https://github.com/fg-labs/bwa-mem3/pull/1010)). The
  records are the same, only where they land differs; use `-o ./-` for a file
  named `-`.
- **Mutually exclusive with `--fast`.** Passing both is a hard error
  (`--compat and --fast are mutually exclusive`), because `--compat` asks for
  parity with a pinned upstream while `--fast` deliberately *changes alignments*
  away from both — so `--fast --compat=bwa-mem2` would produce a
  diff-clean-*looking* stream over genuinely
  different alignments, defeating the parity-validation purpose. `--compat` is
  for the drop-in profile. (`--compat=off --fast` is fine: `off` selects no
  target.)
- **Every bwa-mem3-only alignment lever is rejected — overridable with `--compat-allow-divergent`.**
  Any bwa-mem3-only option that changes alignments or MAPQ is a hard error under
  `--compat`, because the upstream has no such knob and so cannot reproduce the
  output at any setting: `--smem-dedup`, `--adaptive-band`, `--max-extend-chains`,
  `--min-ext-len`, `--extend-tie-frac`, `--rescue-kmer`,
  [`--max-rescue-window`](mem.md#--max-rescue-window-int--skip-mate-rescue-over-long-windows-opt-in-not-byte-identical),
  `--supp-rep-hard-cap`, `--seed-order`, `--chunk-cap`,
  [`--proper-pair-from-emitted`](mem.md#--proper-pair-from-emitted--derive-flag-0x2-from-the-emitted-alignment),
  [`--tie-break name`](mem.md#--tie-break-str--what-seeds-equal-score-tie-breaks),
  [`--alt-project`](mem-alt-project.md)
  and an [`--insert-size-file`](mem.md#--insert-size-file-file--insert-size-distribution-from-pestat)
  that `-I` cannot express (that option says which files it can).
  [`--md none`](mem.md#--md-str--which-md-tag-to-write) is refused the same way: it
  changes no alignment, but both upstreams always write `MD`.
  The error names the offending flags (`--compat and these levers are mutually
  exclusive: ...`). Pass **`--compat-allow-divergent`** to downgrade
  the refusal to a warning and proceed: you keep the target's *output
  conventions* (tag/header shaping) while a bwa-mem3 lever is engaged, but the
  output is then **not** byte-identical to the target (the `@PG` `CL:` record
  already documents which flags ran). Shared knobs the upstream also has (scoring
  `-A`/`-B`, `-k`/`-w`/`-r`, `-T`, …) are *not* guarded — changing one just moves
  both sides to the same operating point, so byte-identity still holds at
  ordinary gap costs, with exceptions. Examples are an insertion gap open of 0
  (`-O x,0` or `-O 0`), where bwa's mate rescue (and bwa-mem2's below
  AVX-512BW) under-scores some insertions; gap costs large enough to wrap the
  alignment kernels' lanes; and mate rescue at an effective `-B 128`, even at
  ordinary gap costs, where bwa's 8-bit rescue stops early (see
  [below](#compat-exceptions)).
- **`-u` and a `-z` other than 0.80 are rejected under `--compat=bwa-mem2` (same override), accepted under `--compat=bwa-mem`.**
  `-u` changes no alignment, but its `XB:Z` tag exists only in bwa 0.7.18 and
  later: bwa-mem2 v2.2.1 forked at 0.7.17 and has no `-u`, so no bwa-mem2 output
  can match. bwa's `-u` writes the same `XB:Z` as bwa-mem3, so
  `--compat=bwa-mem -u` is accepted. `--compat-allow-divergent` downgrades the
  bwa-mem2 refusal to a warning and writes `XB:Z`
  ([#690](https://github.com/fg-labs/bwa-mem3/pull/690)). `-z` arrived in the
  same bwa release; bwa-mem2 has no `-z` and fixes the ratio at 0.80, so only
  another value is refused
  ([#1007](https://github.com/fg-labs/bwa-mem3/pull/1007)).
- **Some bug fixes apply under both targets.** They are exceptions to the
  byte-identity promise, each marked "all targets including both `--compat`
  targets" in
  [Equivalence's divergence list](../whats-different/equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture).
  One is the `.alt` reader: a `.alt` file of bare names whose last line has no
  final newline now flags that last name ALT, where bwa 0.7.19 and bwa-mem2
  v2.2.1 drop it ([#1009](https://github.com/fg-labs/bwa-mem3/pull/1009)). A
  whole SAM-format `.alt`, such as GRCh38's, is read as before; one cut off
  inside its first QNAME is read as bare names. See
  [Equivalence → Methylation ALT projection](../whats-different/equivalence.md#methylation-alt-projection).
- **`--compat` keeps the default contained-seed extension skip.** The compat
  policy is proof-based: a target keeps every optimization that is byte-identical
  by construction or proven inside a code-enforced envelope, and drops only
  output shaping. The
  [contained-seed extension skip](mem.md#--keep-contained-ext--opt-out-of-the-contained-seed-extension-skip)
  is byte-identical to the reference extension path by construction (the
  argument is described there), so it stays on under both
  targets and keeps its speedup. It is not a guarded lever: `--compat
  --keep-contained-ext` is accepted and runs the reference path, and the
  deprecated `--skip-contained-ext` is accepted as a no-op.
- **The escape hatch does not relax `--fast` or `--meth`.** Those stay hard
  errors even with `--compat-allow-divergent`, because they are category errors,
  not divergences: `--fast` is an opaque multi-flag bundle (not a single knob a
  user could sanely override), and no target has a bisulfite mode, so
  "byte-identical to X under `--meth`" is undefined rather than merely violated.
- **An `@HD` in `-H` warns but is allowed.** bwa-mem3 moves the user's `@HD`
  to the first line, wherever it sits in `-H`, so the header is spec-valid
  (`@HD` must come first). Neither target does that — bwa emits `-H` records after `@SQ` and
  bwa-mem2 has no `@HD` handling at all — so the header differs from the target
  in **line order**. Records are unaffected.

  This is not rejected, unlike `--fast`, `--meth` and the bwa-mem3-only
  alignment levers above, because it is an explicit and coherent request: *give
  me a valid SAM header, everything else the same*. Those change what the records
  say — `--fast` silently moves alignments, `--proper-pair-from-emitted` moves
  `FLAG` `0x2`, `--meth` is a different mode — and a user cannot see any of them
  in their own command line. An `@HD` they typed, they can.

  Any `@HD` in `-H` diverges and warns, wherever it sits: the first one is moved
  to the first line and any later one is dropped. Every other `-H` record (`@RG`,
  `@CO`, `@PG`, `@SQ`) and every `-R` line bwa-mem3 accepts compose with
  `--compat` normally. Which `-R` lines are accepted is not quite the same as
  in the targets, and `--compat` does not change it. An `-R` line with an empty
  `ID:` (`-R '@RG\tID:\tSM:x'`) is refused under every mode, while bwa 0.7.19
  and bwa-mem2 v2.2.1 accept it, exit 0 and write no `RG:Z` on any record
  ([#1003](https://github.com/fg-labs/bwa-mem3/pull/1003)). An `-R` value
  holding a literal TAB character is accepted, as in bwa-mem2 v2.2.1, while bwa
  0.7.19 refuses it, so `--compat=bwa-mem` runs a command line that bwa rejects.
  See [Equivalence with bwa-mem2 → Byte-identical output
  (`--compat`)](../whats-different/equivalence.md#byte-identical-output---compat).
  An `-H`
  path that cannot be opened is an error under `--compat` as everywhere else
  ([#1015](https://github.com/fg-labs/bwa-mem3/pull/1015); see
  [`-H`](mem.md#-h-strfile--extra-header-lines)).
- **Paired files with different read counts are an error on every target.**
  Both upstreams warn and exit 0 with the pairs read so far; bwa-mem3 exits 1
  under `--compat` too (see [Read inputs](mem.md#read-inputs) and
  [Equivalence](../whats-different/equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture)).
  Input with equal read counts that reads without error is unaffected.
- **SAM, BAM and CRAM read input is an error on every target**, where both
  upstreams read it as FASTQ (see [Read inputs](mem.md#read-inputs)).
- **Non-`--meth` only; combining them is a hard error**
  (`--compat is not supported with --meth`). Neither target has a bisulfite
  mode, so byte-identity is undefined under `--meth`, which also emits
  methylation-specific tags that no target models.
- **The two targets differ on every mated record, by design.** This is worth
  stating because "both upstreams are the same aligner" invites the opposite
  assumption. Measured on a 4.06 M-pair GRCh37 run, bwa 0.7.19 and bwa-mem2
  v2.2.1 differ on **all 8,116,326 records** — and on **0** once `MQ:i` is
  stripped. So the two targets are not interchangeable today, and picking the
  wrong one produces a diff on essentially every record with a mapped mate.
- **Evidence.** `--compat=bwa-mem` is validated at **322,978,938 alignment
  records across two reference builds** (GATK hg38 and hs37d5), every record
  byte-identical to a real `bwa` 0.7.19 run; `--compat=bwa-mem2` at 22.5 M
  records plus full header byte-identity on both the SAM-text and `--bam` paths.
  Both also carry a phiX-scale end-to-end check in the regression suite. The
  datasets, hosts, architectures and SIMD tiers behind those totals — and the
  one path they leave untested — are itemized in [Equivalence → Byte-identical
  output](../whats-different/equivalence.md#byte-identical-output---compat),
  which is the single scope of record for both targets. Read it before treating
  either number as a general guarantee.
- **Where the upstreams disagree, each target follows its own.** On a record
  where bwa and bwa-mem2 emit different alignments, `--compat=bwa-mem` matches
  bwa and `--compat=bwa-mem2` matches bwa-mem2; the two known records are the
  ones described above. An audit of bwa 0.7.17…0.7.19 finds no change to
  seeding, chaining, extension, pairing, MAPQ or dedup, so no further such
  record is expected from that side — but the tail is not proven empty, and a
  new one would be modeled the same way rather than left to one target.

**The second is the suffix-array sentinel offset**
([#469](https://github.com/fg-labs/bwa-mem3/pull/469)). bwa-mem2's pipelined SA
lookup dropped the accumulated LF-walk offset when the walk reached the sentinel
(`$`) row, reporting any hit within the first few bases of the *concatenated*
reference up to a few bases too far left; bwa's `bwt_sa` accounts for the walk
and does not. The default and `--compat=bwa-mem` report the correct coordinate;
`--compat=bwa-mem2` reproduces bwa-mem2 v2.2.1's dropped offset, because
reproducing that release's records is its contract. It is latent on hg38 (which
opens with a long `N` run) but reachable on small or custom references — viral,
amplicon, bacterial, and test fixtures — where contig 0 is immediately mappable.

See [Equivalence with bwa-mem2 → Byte-identical output
(`--compat`)](../whats-different/equivalence.md#byte-identical-output---compat).

## Where `--compat` output differs from its target {#compat-exceptions}

`--compat` output can differ from its target when a lever is forced with
`--compat-allow-divergent` or `-H` carries an `@HD` (both warn, see the notes
above; the `@HD` warning is suppressed below `-v 2`, the header still
differs), and in mate rescue at an insertion gap open of 0 (`-O x,0` or `-O 0`).
That last case is silent: `-O` is the upstreams' own flag, but bwa's striped
mate-rescue kernel (and bwa-mem2's below AVX-512BW) under-scores some
insertions there, and bwa-mem3 keeps the exact score in every mode, `--compat`
included, while both gaps' costs fit the kernel's lanes and the score stays
within the 32767 cap that bwa's rescue shares. The costs fit when `o_ins + e_ins`
and `o_del + e_del` are each below 256 on the 8-bit kernel, 65536 on the 16-bit
one. A sum that reaches its limit wraps: the score may not be exact, and output
can differ at any insertion gap open. Mate rescue at an effective `-B 128`,
where bwa's 8-bit rescue stops early, can differ too, and bwa-mem3
also keeps a number of upstream bug fixes under every target. One of those
concerns ordinary input, interleaved [`-p`](mem.md#-p--smart-pairing) input that holds
both pairs and unpaired reads; the others change output only on unusual input or
scoring. [Equivalence → Where `--compat`
output differs from its target](../whats-different/equivalence.md#compat-exceptions)
is the full record, with the measurement.

---

**See also:**
[CLI Reference — mem](mem.md) ·
[Alignment modes](../whats-different/modes.md) ·
[Equivalence with bwa-mem2](../whats-different/equivalence.md)
