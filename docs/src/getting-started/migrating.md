# Coming from bwa or bwa-mem2

bwa-mem3's **command line is a drop-in for `bwa mem` (the original BWA) and
`bwa-mem2`** — same subcommand, same flags, same FASTQ inputs. The one catch is
the index: a `bwa-mem2` index is reused as-is, but a `bwa` (v1) index must be
converted once (different format) before that unchanged command line applies.
Three things are worth knowing before you switch.

## 1. Convert the index (bwa) — or reuse it (bwa-mem2)

bwa-mem3 uses the bwa-mem2 index format (`ref.fa.bwt.2bit.64` + `ref.fa.pac`,
read on demand via *pac-fetch*).

- **Coming from `bwa` (v1):** your `bwa index` files use a **different**
  FM-index format (`.bwt` / `.sa`), which `mem` cannot read. Convert them once
  ([#1049](https://github.com/fg-labs/bwa-mem3/pull/1049)):

  ```bash
  bwa-mem3 convert-index ref.fa
  ```

  This writes `ref.fa.bwt.2bit.64` beside the `bwa` files, which stay as they
  are and stay usable by `bwa`. It needs neither the FASTA nor the memory of a
  build; see [`convert-index`](../cli/convert-index.md).

  To rebuild from the FASTA instead, run `bwa-mem3 index --force ref.fa`. The
  `bwa` index's `.amb`, `.ann` and `.pac` share names with bwa-mem3's, so
  `index` stops with `output exists` unless `--force` lets it replace them
  (`.bwt` and `.sa` are left alone). If you still need the `bwa` index, build
  at a new prefix instead (`bwa-mem3 index -p ref-mem3 ref.fa`) and align
  against that prefix.

- **Coming from `bwa-mem2`:** your existing index works **as-is, no rebuild**,
  for ordinary alignment. This is a supported compatibility guarantee: bwa-mem3
  reads the `.bwt.2bit.64` and `.pac` your `bwa-mem2 index` already produced.
  The exception is an index whose FASTA repeats a contig name or has a contig
  longer than 2,147,483,647 bases: it is refused, and must be rebuilt from a
  corrected FASTA
  ([#1000](https://github.com/fg-labs/bwa-mem3/pull/1000)).
  A bwa-mem2 `.bwt.2bit.64` uses the legacy layout, without the trailing
  sample-rate tag that bwa-mem3 writes
  ([#445](https://github.com/fg-labs/bwa-mem3/pull/445)), and bwa-mem3 reads
  it at the default sample rate. bwa-mem3 ignores the `.0123` file and no
  longer builds one ([#177](https://github.com/fg-labs/bwa-mem3/pull/177)); pass
  `index --emit-unpacked-ref` only if some other tool still needs it. The
  reverse does not hold. bwa-mem2 needs `.0123`, which bwa-mem3 does not write
  by default. bwa-mem2 also reads the suffix-array samples only at its fixed
  default rate (`-u 3`), so an index built with `index -u` or rewritten with
  `re-sa -u` at any other rate has a differently sized table that bwa-mem2
  misreads, which can give wrong alignments.

  Methylation alignment (`mem --meth`) needs the converted seed index
  ([#174](https://github.com/fg-labs/bwa-mem3/pull/174)), which bwa-mem2 does
  not build; build it with `bwa-mem3 index --meth`. That also rebuilds the
  ordinary index files, so if a bwa-mem2 index is already at the prefix it stops
  with `output exists`. Choose one:

  - **A new prefix (`-p`)** keeps the bwa-mem2 index in place and is the safer
    choice. If the new prefix already holds an `.alt` or `.hdr` file,
    `index --meth` stops there too, and with `--force` it deletes any such file
    the source FASTA does not provide without replacing it. A leftover `.alt`
    changes ALT-contig handling and a `.hdr` changes the SAM header, so move or
    remove those files yourself before building rather than relying on
    `--force`.
  - **`--force` at the same prefix** deletes the bwa-mem2 `.amb`, `.ann`,
    `.pac`, `.bwt.2bit.64` and `.0123` before it builds their replacements, so
    a failed build can leave the prefix with no usable index. Back up the
    bwa-mem2 index first. A new `.0123` is written only if you add
    `--emit-unpacked-ref` to an ordinary `--meth` build. `--meth-only` rejects
    `--emit-unpacked-ref` and does not rebuild `.bwt.2bit.64` either, so after
    it that prefix supports neither ordinary alignment nor a tool that needs
    `.0123`; use a new prefix if you need either.

See [Indexing the reference](../user-guide/indexing.md) for details.

Ordinary `index` refuses an existing output artifact unless `--force` is
supplied, unlike upstream `bwa index`. With `--force`, ordinary indexing builds
the new index in a staging directory and installs it only once it is complete,
so a failed build keeps the old index; the final moves are not atomic as a set,
and `--meth` replacement is not transactional. Do not rebuild a prefix while
another process loads it, and drop staged copies first with `shm -d`. This
overwrite guard does not change the disk format or prevent loading an existing
bwa-mem2 index. See the [force
policy](../cli/index-cmd.md#--force--replace-existing-index-artifacts).

## 2. The command line is the same

Every `bwa mem` flag is accepted, so an existing invocation runs unchanged —
swap the binary and go:

```bash
# was: bwa mem -t 16 -R '@RG\tID:s1\tSM:s1' ref.fa R1.fq.gz R2.fq.gz > out.sam
bwa-mem3 mem -t 16 -R '@RG\tID:s1\tSM:s1' ref.fa R1.fq.gz R2.fq.gz > out.sam
```

bwa-mem3 adds a few flags on top (none change default behavior): `--bam[=N]`
(emit BAM directly), `--meth` (native bisulfite/EM-seq), `--supp-rep-hard-cap`
and `--min-ext-len` (opt-in tuning), and `--proper-pair-from-emitted` (opt-in;
moves `FLAG` `0x2` away from what bwa and bwa-mem2 emit, so it is a hard error
with `--compat`, overridable via `--compat-allow-divergent`), and `--tie-break name`
(opt-in; seeds equal-score tie-breaks from the read name instead of its input
position, also a hard error with `--compat`), and `--alt-project keep-alt|primary` (opt-in; lets ALT
haplotypes decide where a read is placed, writing it on the primary assembly, and with
`primary` leaves every ALT contig out of the header and alignment fields, though the `XL:Z`/`OA:Z`
provenance tags still name them; also a hard error with `--compat`), and
`--insert-size-file FILE` (opt-in; pairs every batch against the insert-size
distribution the new `bwa-mem3 pestat` subcommand estimated once from a sample of
the whole input, so the distribution no longer depends on `-K`, `-t` or input
order; equal-score pairings still follow input position unless `--tie-break name`
is also given; a file with FF, RF or RR estimated, or FR std 0, is a hard error
with `--compat`).
See the [CLI reference](../cli/mem.md) and [pestat](../cli/pestat.md).

Other opt-in flags that leave default output unchanged: `--md short|none` (a
shorter `MD` under `--meth`, or none at all), `--seed-order local-longest`
(reorders seeds before chaining, [#186](https://github.com/fg-labs/bwa-mem3/pull/186);
not byte-identical), `--chunk-cap` (bounds the auto-scaled batch size at high
`-t`, [#298](https://github.com/fg-labs/bwa-mem3/pull/298); when it engages it
can re-partition the input, which can change pairing, mate rescue and `MAPQ`, so
the records may not be byte-identical to bwa or bwa-mem2; `-K` takes precedence
over it), `--fastq-list` (several FASTQs from a CSV file, each with its own read
group), and `--legacy-reader` (the previous input
reader, for A/B baselining). Any `--seed-order` other than `off`, an explicit
nonzero `--chunk-cap`, and `--md none` are hard errors with `--compat` too, with
the same override (`--compat-allow-divergent` runs them with a warning instead).
`--seed-order off` and `--chunk-cap 0` are accepted; the
`BWA_MEM3_CHUNK_CAP` sweep override is not checked by `--compat`. The CLI reference
lists the rest, including the `--fast` speed preset.

## 3. Output is equivalent, not byte-identical

Where each read maps — position, CIGAR, MAPQ, FLAG — is preserved on the data
we have tested, but the SAM byte stream is **not** identical to bwa/bwa-mem2:
bwa-mem3 emits a few additional tags, converges per-architecture SIMD
`score2`/MAPQ toward the scalar reference, and breaks ties deterministically.
If you validate against a previous bwa/bwa-mem2 release, expect (and audit)
these differences — see [Equivalence with bwa-mem2](../whats-different/equivalence.md)
for the field-by-field comparison and a per-PR trail. For a byte-clean `diff`
of the **alignment records** against a specific bwa/bwa-mem2 golden, run
`--compat=<target>` and exclude the `@PG` line from both sides — it still names
`bwa-mem3` and is unmatchable by construction. A few settings still differ
under `--compat`, among them an insertion gap open of 0 (`-O x,0`); see
[Where `--compat` output differs from its target](../whats-different/equivalence.md#compat-exceptions).
See [Alignment modes: plain, `--compat`, `--fast`](../whats-different/modes.md) for
which mode fits which situation.

**Use `-K` on both sides when you validate.** The default batch size is
`chunk_size × -t` in all three tools, and each batch's `mem_pestat` insert-size
estimate comes from the reads in that batch — so a run at `-t 16` and a run at
`-t 32` can legitimately differ on a few records, in bwa-mem2 as much as in
bwa-mem3. Pinning `-K` to the same value on both binaries removes that variable
and makes the diff attributable to the aligner:

```bash
bwa-mem2 mem -t 16 -K 100000000 ref.fa R1.fq.gz R2.fq.gz > mem2.sam
bwa-mem3 mem -t 16 -K 100000000 ref.fa R1.fq.gz R2.fq.gz > mem3.sam
```

## Recommended migration sequence

1. **Install** bwa-mem3 — see [Installation](installation.md).
2. **Index** (convert from `bwa`, or reuse a `bwa-mem2` index — see above).
3. **Run the drop-in profile first** — no extra flags — and validate against
   your current pipeline so the only changed variable is the binary.
4. **Then opt into the recommended profile** (`-m 10 -y 0`) for bwa-mem3's best
   speed/accuracy trade-off. See
   [Settings profiles: drop-in vs recommended](../best-practices/settings-profiles.md).

---

**See also:**
[Installation](installation.md) ·
[Quick start: align paired-end FASTQs](quick-align.md) ·
[Settings profiles: drop-in vs recommended](../best-practices/settings-profiles.md) ·
[Equivalence with bwa-mem2](../whats-different/equivalence.md) ·
[What's Different from bwa-mem2](../whats-different/overview.md)
