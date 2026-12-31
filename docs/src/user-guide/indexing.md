# Indexing the reference

Before aligning reads, bwa-mem3 builds an FM-index from the reference FASTA.
The index is read back from disk at the start of every `mem` run, so it is
built once and reused indefinitely.

## Basic indexing

```bash
bwa-mem3 index ref.fa
```

The command writes four files alongside the input FASTA:

| File | Contents |
|------|----------|
| `ref.fa.bwt.2bit.64` | Burrows-Wheeler Transform, 2-bit packed, 64-bit offsets |
| `ref.fa.amb` | Coordinates and counts of ambiguous (N) bases |
| `ref.fa.ann` | Sequence names and lengths |
| `ref.fa.pac` | Forward sequence, 2-bit packed (one base per 2 bits) |

The `.bwt.2bit.64` file dominates disk usage. For the human reference (hg38),
expect roughly 11 GB total across all four files.

> **Note — reusing an existing index**
>
> - **From `bwa-mem2`:** an index built by `bwa-mem2 index` works as-is — no
>   rebuild, for ordinary (non-`--meth`) alignment. This is a supported
>   compatibility guarantee, not an accident of the format. The exception is an
>   index whose FASTA repeats a contig name or has a contig longer than
>   2,147,483,647 bases, which is refused and must be rebuilt from a corrected
>   FASTA ([#1000](https://github.com/fg-labs/bwa-mem3/pull/1000)).
>   `mem` reads the
>   bwa-mem2 `.amb`, `.ann`, `.pac` and `.bwt.2bit.64`, and does not need
>   `.0123` (it is never opened; pac-fetch,
>   [#177](https://github.com/fg-labs/bwa-mem3/pull/177)). A bwa-mem2
>   `.bwt.2bit.64` uses the legacy layout (header, occurrence table,
>   suffix-array samples, sentinel). Every file bwa-mem3 writes, at any sample
>   rate including the default, adds a trailing 8-byte sample-rate tag
>   (introduced with `index -u`,
>   [#445](https://github.com/fg-labs/bwa-mem3/pull/445)). `mem` detects the
>   untagged legacy layout from the file size and reads it at the default rate
>   (`-u 3`).
> - **The reverse is not guaranteed:** bwa-mem2 requires `.0123`, which
>   bwa-mem3 does not write unless you pass `--emit-unpacked-ref`. bwa-mem2
>   also reads the suffix-array samples only at the default rate (`-u 3`), so
>   it misreads an index built with `index -u` or rewritten with `re-sa -u` at
>   any other rate, which can give wrong alignments. A `--meth` index cannot
>   come from bwa-mem2: bwa-mem3 adds the converted `.meth.*` seed index
>   ([#174](https://github.com/fg-labs/bwa-mem3/pull/174)); build it with
>   `bwa-mem3 index --meth`, either at a new prefix (`-p`) or with `--force`
>   at the same one. See the migration guide for what `--force` removes and
>   why a new prefix is the safer choice.
> - **From `bwa` (v1):** a `bwa index` uses a different FM-index format
>   (`.bwt` / `.sa`), which `mem` cannot read. Convert it with
>   [`bwa-mem3 convert-index ref.fa`](../cli/convert-index.md), which writes
>   `ref.fa.bwt.2bit.64` beside the `bwa` files and shares their `.amb`, `.ann`
>   and `.pac` ([#1049](https://github.com/fg-labs/bwa-mem3/pull/1049)). Or
>   rebuild from the FASTA with `bwa-mem3 index --force ref.fa` (`--force`
>   replaces those three files), or at a new prefix with `-p`.
>
> See [Coming from bwa or bwa-mem2](../getting-started/migrating.md).

<!-- Separates adjacent blockquotes: a bare blank line between two of them is
     ambiguous (markdownlint MD028) and some renderers fuse them into one. -->

> **Note — ALT-aware references**
>
> If the reference has a `<prefix>.alt` file *and* a `<prefix>.hdr` /
> `<baseprefix>.dict` header sidecar, `index` warns when the sidecar's `@SQ`
> records lack `AH:*` on the ALT contigs — a Picard/GATK `.dict` never has
> them. See [`@SQ` in Output](output.md#sq) for why, and how to fix it.

<!-- Separates adjacent blockquotes -- see above. -->

> **Note — no `.0123` by default**
>
> Earlier releases (and bwa-mem2) also wrote `ref.fa.0123`, an *unpacked*
> forward+reverse reference (~8× the `.pac`; ~6.4 GB on hg38). bwa-mem3 no longer
> builds it: `mem` reconstructs the bases it needs directly from the packed
> `.pac` on demand (*pac-fetch*), so `.0123` is never read. Output is byte-for-byte
> identical. Pass `--emit-unpacked-ref` to `index` if you need the file for an
> external tool that still requires it (e.g. bwa-mem2):
>
> ```bash
> bwa-mem3 index --emit-unpacked-ref ref.fa   # also writes ref.fa.0123
> ```
>
> `mem` ignores any `.0123` present and always pac-fetches from `.pac`.

## Methylation index (`--meth`)

```bash
bwa-mem3 index --meth ref.fa
```

Methylation mode builds a **dual index**: the normal FM-index over the original
reference (at the bare prefix), plus a converted **seed** index under the `.meth`
prefix. The seed index is built over a per-strand-converted FASTA
(temporary unless `--keep-meth-fasta` is requested) whose contigs are doubled (`f`-prefixed C→T, `r`-prefixed G→A):

```text
# normal index over the original reference (used for scoring/extension)
ref.fa.amb
ref.fa.ann
ref.fa.bwt.2bit.64
ref.fa.pac
# converted seed index (used only for seeding)
ref.fa.meth.amb
ref.fa.meth.ann
ref.fa.meth.bwt.2bit.64
ref.fa.meth.pac
```

> **Note — neither index ships a `.0123`**
>
> By default, neither the original index nor the `.meth` seed index writes an
> unpacked `.0123`. `mem --meth` seeds against the seed FM-index but scores/extends
> against the **original** reference, whose bases it pac-fetches from
> `ref.fa.pac` — so the original `.0123` (~6.4 GB) is unnecessary, and the seed's
> unpacked bases are never read at all (~13 GB). Skipping both saves ~19 GB of
> disk on hg38, while the runtime RSS reduction comes from avoiding the original
> `.0123` load. (`--emit-unpacked-ref`
> applies to the original index only, for bwa-mem2 compatibility; the seed never
> needs one.)

The `.meth` seed FM-index is roughly twice the size of the normal FM-index (its
contigs are doubled), so a `--meth` build is larger than a plain build but well
under 3× (by default no `.0123` is written; `--emit-unpacked-ref` adds it for the
original index only). For hg38, budget roughly 34 GB for the dual-index output and separately allow at least 7 GB in the scratch directory for the doubled converted FASTA. If output and scratch share a filesystem, add these budgets together. The converted FASTA is removed by default; `--keep-meth-fasta` also requires room for a retained copy beside the output.

> **Tip — Pass the original-reference output prefix to mem, not the seed index**
>
> When running `bwa-mem3 mem --meth`, pass the original-reference output prefix (`ref.fa` by default, or the `-p` value);
> bwa-mem3 finds `ref.fa.meth.*` automatically. A legacy `ref.fa.bwameth.c2t`
> index from an older release is **not** usable — rebuild with
> `bwa-mem3 index --meth` (see
> [Migrating from bwameth.py c2t](../methylation/external-c2t.md)).

### Minimal methylation output and safe rebuilds

```bash
bwa-mem3 index --meth --meth-only -p /idx/hg38 ref.fa.gz
bwa-mem3 mem --meth /idx/hg38 R1.fq.gz R2.fq.gz
```

`--meth-only` packs the original `.amb/.ann/.pac` without constructing its FM-index, leaving seven index files plus optional metadata. Ordinary alignment cannot use this minimal layout. The doubled seed build still sets the memory requirement. `--meth-only --emit-unpacked-ref` is rejected.

`-p` works with `--meth` and preserves source ALT and header/dictionary metadata at the output prefix, not on converted seed contigs. Existing index outputs require `--force` before replacement. Force only replaces known artifacts, rejects unsafe aliases/symlinks/directories, and removes stale files when switching layouts. Ordinary indexing also requires `--force` when any known output artifact exists. It leaves sidecars and `.meth.*` files untouched; an existing `.0123` is rewritten only with `--emit-unpacked-ref`. Unlike upstream `bwa index`, neither mode overwrites by default. Ordinary indexing builds the new index in a staging directory beside the prefix and installs it only once it is complete, so a failed forced build leaves the old index usable; until then both indexes occupy disk. The final moves are not atomic as a set: an interruption or error during them leaves an index with no `.bwt.2bit.64`, which refuses to load, and a signal or crash can leave a `<prefix>.tmp*` directory to remove (see the [index CLI](../cli/index-cmd.md#--force--replace-existing-index-artifacts)). `--meth` replacement is not transactional: it removes the old artifacts before writing, so a failure leaves a partial index with no files from the old build. Do not rebuild a prefix while readers use it; drop any staged copy with `shm -d` first. The on-disk index format is unchanged.

Conversion is always fresh in unique scratch selected by `--tmp-dir`, `BWA_INDEX_TMPDIR`, `TMPDIR`, then `/tmp`. Use `--keep-meth-fasta` to retain `<prefix>.meth.fa`. Scratch cleanup covers success and handled failures, including `exit()`; SIGKILL and machine failure can leave temporary directories behind. See the [index CLI](../cli/index-cmd.md) for the full lifecycle and collision policy.

## Output file locations

Index files are written to the same directory as the input FASTA by default.
The input path is taken verbatim as a prefix — you can pass an absolute path to
write into a different directory:

```bash
bwa-mem3 index /data/indexes/hg38/hg38.fa
# writes hg38.fa.bwt.2bit.64, etc. into /data/indexes/hg38/
```

## Time and memory

Index construction is **multi-threaded**. `index -t` defaults to the detected
core count (cgroup-aware), and `--max-memory` defaults to the memory available
to the process less a reserve of `min(max(2 GiB, 5%), 50%)` — a batch build is
allowed to use the host it was given. The reserve never exceeds half of total, so
a host below 4 GiB still gets a usable budget (a 1 GiB host budgets 512 MiB).

Peak memory is estimated at **4 bytes per base of doubled text**, i.e. ~24 GiB
for hg38. Below ~1.07 Gbp the build uses a full suffix array instead and the
cost is ~8 bytes per base. For a larger genome a denser `-u` raises the figure, as
the samples are held in memory: to ~11 bytes per base at `-u 0`, ~66 GiB for hg38.
`--max-memory` is a precondition checked before the
build starts, not a spill target: a reference that does not fit the budget is
rejected up front (exit code 3) rather than built more slowly. The packed
reference is staged beside the output and moved into place only after the check
passes, so a rejected build leaves an index already at the prefix intact
([#818](https://github.com/fg-labs/bwa-mem3/pull/818)). Budget hg38 on a host
with ~26 GiB of RAM or more. The rejection message names the `--max-memory`
value that would clear the estimate and, when the budget was automatic, the
host size that would work without an override; with an explicit `--max-memory`
it suggests raising that value. In either case, if a denser `-u` raised the
estimate, it also gives the requirement at the default `-u 3`.

`--meth` needs about **twice** that, because it builds a second index over a
per-strand-converted reference whose text is twice as long: ~48 GiB estimated
for hg38, so budget a host with ~51 GiB of RAM or more. Between ~0.54 and
~1.07 Gbp it needs no more than a plain build: only the seed's text is long enough
for the batched sort, which costs half as much per base. Both builds run in one
process and the first does not fully release its memory before the second
starts, so the per-base figures above already account for that overlap.

> **Warning — `--max-memory` is a preflight check, not a spill target**
>
> `index` estimates its peak memory and exits with code 3 if the estimate
> exceeds `--max-memory`; it never spills to disk to fit a smaller budget. The
> check runs before any index file is written, for plain and `--meth` builds
> alike, so a rejected rebuild leaves an existing index at the prefix intact.
> For `--meth` on hg38 the estimate is ~48 GiB; `--meth-only` does not lower it,
> because the check runs before that option changes what is built. The
> measured peak can be well below the estimate, but the estimate decides.
>
> The default budget is physical RAM, capped by the cgroup memory limit visible
> at the root of `/sys/fs/cgroup` (`memory.max`, or v1
> `memory/memory.limit_in_bytes`), less the reserve described above. The
> process's own cgroup is not read, so a workflow manager's task request is
> honored only when its limit appears there, for example in a container with its
> own cgroup namespace; otherwise pass `--max-memory` explicitly. In a
> workflow manager, either pass `--max-memory` equal to the task memory
> and request at least the estimate, or request the estimate plus the reserve
> (~51 GiB for a `--meth` hg38 build), or build the index once on a large host
> and stage it as an input.

Below ~1.07 Gbp (~0.54 Gbp for the `--meth` seed), bwa-mem3 builds the suffix array with
[libsais](https://github.com/IlyaGrebnov/libsais), whose OpenMP-parallel
construction is faster and leaner than the original bwa-mem2 approach. For a
larger genome it sorts the suffixes in batches and holds only the samples that the
index stores, which at `-u 0` is the whole suffix array. Both write the same index
files: compared byte for byte on GRCh38 on an Apple M3 Ultra (arm64, NEON) and an Intel Xeon Platinum 8488C (x86-64, AVX2 build floor), and by CI on small references. Neither adapts to the memory budget — see the
per-base costs above. The batched sort takes longer on a highly repetitive genome. See
[Performance improvements](../whats-different/performance.md) for benchmark
numbers.

> **Warning — Do not index over a live shared-memory segment**
>
> If you have previously staged the index into shared memory with `bwa-mem3 shm`,
> drop the segment first before re-indexing:
>
> ```bash
> bwa-mem3 shm -d && bwa-mem3 index --force ref.fa
> ```
>
> Rebuild only if `shm -d` succeeds: when it cannot remove a staged index it exits non-zero and
> that index stays staged.
>
> Before attaching a staged segment, `bwa-mem3 mem` compares its content with the
> index files on disk. When it sees that the index was rebuilt from another
> reference, it warns, does not attach, and loads its own copy from disk, and
> every run pays for its own copy until you drop and restage. That comparison
> samples the index and is a safety net, not a guarantee, so do not rely on it
> in place of `shm -d`. See
> [Quick start: shared-memory index](../getting-started/quick-shm.md).

## Suffix-array sample rate (`-u`)

`index -u INT` sets how densely the suffix array is sampled: one row in
`1 << INT` is stored (default `3`, one in 8). SA resolution walks back to the
nearest stored sample, so a denser table (smaller `INT`) resolves faster at the
cost of a larger index and more resident memory. Most users should keep the
default.

You do not have to rebuild from FASTA to change this later. The
[`re-sa`](../cli/re-sa.md) command resamples an existing index's SA table in
place — denser or coarser — producing a file byte-identical to `index -u` at the
target rate, and [`shm -u`](../cli/shm.md#-u-int--densify-the-staged-sa-sample-table)
stages a denser table into shared memory without touching disk at all.

## Arch flags and the index format

The FM-index format is architecture-independent. A single index works
across every SIMD tier and every supported platform: the x86 binary's
AVX2 / AVX-512BW dispatch paths and the arm64 NEON binary all read the
same on-disk layout.

---

**See also:**
[Quick start: align paired-end FASTQs](../getting-started/quick-align.md) ·
[Quick start: methylation alignment](../getting-started/quick-meth.md) ·
[Quick start: shared-memory index](../getting-started/quick-shm.md) ·
[Performance improvements](../whats-different/performance.md) ·
[CLI Reference: index](../cli/index-cmd.md) ·
[CLI Reference: re-sa](../cli/re-sa.md)

## Structural consistency checks

`mem`, `shm` staging and `re-sa` reject malformed FM-index sizes or sample-rate tags and reference-length disagreements between the FM-index and `.ann`. When a packed reference is used, its size and trailing length remainder must agree with `.ann`. Contig names must be unique, the contigs must tile the reference, and ambiguous-base runs must lie inside it in order ([#1000](https://github.com/fg-labs/bwa-mem3/pull/1000)). `mem --meth` and `shm --meth` also compare the original and seed contig metadata. These are cheap structural sanity checks, not content fingerprints: different sequences with the same lengths and compatible names can pass. No on-disk format change or new manifest is required, and legacy untagged bwa-mem2 indexes remain supported.

For a refused set, copy the complete index again or rebuild from the original FASTA with `index --force` (`index --meth --force` for methylation). Drop a staged copy with `shm -d` before rebuilding and staging again.
