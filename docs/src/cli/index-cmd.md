# index

`bwa-mem3 index` builds the FM-index (BWT + suffix array) that `bwa-mem3 mem`
requires for alignment. Run it once per reference; the resulting files sit
alongside the input FASTA and are reused for all subsequent alignment jobs.
Existing index artifacts require `--force` before replacement (see the flag reference).
Spaces, tabs and other whitespace inside FASTA sequence lines are dropped, not indexed as `N` holes as upstream does (see [Correctness fixes](../whats-different/correctness.md#fasta-whitespace)).
Pass `--meth` to build a dual index — the normal index plus a converted `.meth`
seed index — for bisulfite-seq alignment.
A FASTA with an empty record or a name used twice is refused before any output is
touched (see [`--force`](#--force--replace-existing-index-artifacts) for a FASTA that changes during
the build): SAM allows neither an `@SQ` line with `LN:0` nor two with one `SN`. Names are
compared as the index stores them: the first 8192 characters (8191 with `--meth`, whose seed
index puts an `r` or `f` before each), and `(null)` for a header with no name. Loading an
index, from disk or from shared memory, refuses a repeated name, contigs whose
offsets and lengths do not tile the reference, and ambiguous-base runs that lie outside it,
overlap or are out of order. Two kinds of index that an earlier version, bwa or bwa-mem2 built
with exit 0 are therefore refused: one with a repeated name, which must be rebuilt with the names
made unique, and one with a contig longer than 2,147,483,647 bases, which was stored with a
negative length and must be rebuilt with the contig split. One with an empty contig still loads
([#1000](https://github.com/fg-labs/bwa-mem3/pull/1000)).

## Synopsis

```text
{{#include ../../_generated/cli/index.txt}}
```

## Common usage

Build a standard index using all available cores:

```bash
bwa-mem3 index ref.fa
```

Build a methylation-aware index (required before `bwa-mem3 mem --meth`):

```bash
bwa-mem3 index --meth ref.fa
```

Set a 16 GiB preflight memory budget and write scratch data to `/scratch`:

```bash
bwa-mem3 index --max-memory 16G --tmp-dir /scratch ref.fa
```

## Flag reference

### `-p STR` — output prefix

By default, index files are written alongside `<in.fasta>` using the FASTA
path as a prefix (e.g. `ref.fa.bwt.2bit.64`, `ref.fa.pac`, etc.). Use `-p`
to write them to a different base path, such as a dedicated index directory:

```bash
bwa-mem3 index -p /idx/hg38 ref.fa
# writes /idx/hg38.bwt.2bit.64, /idx/hg38.pac, …
# align with: bwa-mem3 mem /idx/hg38 R1.fq R2.fq
```

### `-t INT` — worker threads

Controls the number of threads used during index construction. The default
auto-detects available cores and is cgroup-aware, so it behaves correctly
inside containers and on shared cluster nodes. Set explicitly when you want to
cap CPU usage.

### `--max-memory SIZE` — peak memory budget

Sets the memory budget that `index` checks its estimated peak against before
it builds the index; it does not cap the RAM the build uses. `SIZE`
accepts a `G`, `M`, or `K` suffix (case-insensitive) or a bare byte count. The
default is the memory available to the process less a reserve of
`min(max(2 GiB, 5%), 50%)`, capped by a root-visible cgroup limit (see the
warning below) — index
construction is a one-shot batch job, so the default lets it use the host it
was given. The reserve is the larger of 2 GiB and 5% of total, except that it
never exceeds half of total, so a host below 4 GiB still resolves to a usable
budget (a 1 GiB host budgets 512 MiB) instead of zero.

> **Warning — a preflight check, not a spill target.** If the estimate exceeds
> the budget, `index` exits with code 3 instead of building in less memory.
> Both plain and `--meth` builds run the check before writing any index file,
> so a rejected rebuild leaves an existing index at the prefix intact. For
> `--meth` on hg38 the estimate is ~48 GiB, and `--meth-only` does not lower it.
> The measured peak can be well below the estimate, but the estimate decides.
> The default budget is physical RAM, capped by the cgroup memory limit visible
> at the root of `/sys/fs/cgroup` (`memory.max`, or v1
> `memory/memory.limit_in_bytes`), less the reserve above. The process's own
> cgroup is not read, so a workflow manager's task request counts only when its
> limit appears there (for example in a container with its own cgroup
> namespace); otherwise pass `--max-memory` explicitly. In a
> workflow manager, either pass `--max-memory` equal to the task memory and
> request at least the estimate, or request the estimate plus the reserve
> (~51 GiB for a `--meth` hg38 build), or build the index once on a large host
> and stage it as an input.

Index construction does **not** adapt to the memory budget: the budget is a
precondition that is checked before the build starts, not a target the builder
spills to meet. A reference whose estimated requirement exceeds the budget is
rejected with exit code 3 and a message naming the `--max-memory` value that
would clear it. When the budget was automatic rather than set with
`--max-memory`, the message also names the host RAM that would clear it. The
packed reference is staged beside the output and moved into place only after
the check passes, so a rejected build leaves an index already at the prefix
intact ([#818](https://github.com/fg-labs/bwa-mem3/pull/818)); the output
directory briefly needs room for the new `.pac` alongside the old one. Human
genomes need roughly 4 bytes per base of doubled text (8 below ~1.07 Gbp, where
a full suffix array is built) — about 24 GiB for hg38 — so plan on a host with
~26 GiB of RAM or more. (The `--meth` seed index has twice the text, so for it the
threshold is a ~0.54 Gbp reference.) A denser `-u` raises that, to 11 bytes per base at `-u 0`
(~66 GiB); a build rejected for that reason says so.

### `--tmp-dir PATH` — scratch directory

Scratch directory for intermediate files. Defaults to `$TMPDIR`. A build through a
full suffix array (a reference below ~1.07 Gbp) stages a doubled `.pac` here, and
`--meth` its converted FASTA, so point this at a fast local disk (NVMe or ramdisk)
with room for ~2 bits per base of doubled text, plus ~2 bytes per reference base
with `--meth`. A plain build of a larger reference writes nothing here.

### `-u INT` — SA sample rate

Sets the suffix-array (SA) sample rate to `1 / (1 << INT)`, i.e. one stored
sample per `1 << INT` BWT rows. The default is `3` (one row in 8), which
reproduces the historical bwa-mem2 rate. `INT` must be in `[0, 6]`.

SA resolution walks back (LF-mapping) to the nearest stored sample and adds the
step count, so a **denser** table (smaller `INT`) means fewer steps per resolve
— faster alignment — at the cost of a larger index and more resident memory; a
**coarser** table (larger `INT`) trades resolve speed for a smaller index. Most
users should leave this at the default and only change it if profiling shows SA
resolution is a bottleneck.

You do not have to rebuild from FASTA to change the rate later: the
[`re-sa`](re-sa.md#-u-int--target-sa-sample-rate-shift) command
resamples an existing index's SA table in place, producing a result
byte-identical to `index -u` at the target rate. `--meth` does not accept `-u`
(the seed index's SA rate is fixed).

### `--emit-unpacked-ref` — also write `<prefix>.0123`

Off by default. `bwa-mem3 mem` reconstructs reference bases from the packed
`.pac` on demand (*pac-fetch*), so the unpacked `.0123` (~8× the `.pac`; ~6.4 GB
on hg38) is never read and is not built. Enable this flag only when an external
consumer still requires the file — for example, sharing an index with
[bwa-mem2](../related-projects/bwa-mem2.md), which loads `.0123` directly:

```bash
bwa-mem3 index --emit-unpacked-ref ref.fa   # additionally writes ref.fa.0123
```

For `--meth` the flag applies to the **original** index only; the `.meth` seed
index never needs an unpacked reference.

### `--meth` — build a methylation (dual) index

Builds a **dual index**: the normal FM-index over the original FASTA (at the bare
prefix), plus a converted **seed** FM-index under the `.meth` prefix, built over a
fresh per-strand-converted FASTA (`f`-prefixed C→T and `r`-prefixed G→A doubled contigs). Use `-p PREFIX` to write both indexes elsewhere; the source directory need not be writable. The output parent directory must already exist, and the prefix must not end in `.meth`.

When relocating, source `<in.fasta>.alt` is copied to `<prefix>.alt`. The source `<in.fasta>.hdr` takes precedence over its dictionary fallback (remove trailing `.gz`, then the final filename extension, and append `.dict`); the selected file is copied to `<prefix>.hdr`, a `.hdr` verbatim and a dictionary without its `@HD` lines, which `mem` does not use from a dictionary ([#1043](https://github.com/fg-labs/bwa-mem3/pull/1043)). No metadata is attached to converted seed contigs. Conflicting destination dictionaries or seed sidecars are rejected rather than overwritten.

By default, neither index writes an unpacked `.0123`: `mem --meth` extends against
the original reference (whose bases it pac-fetches from `.pac`), never the seed, so
the original `.0123` (~6.4 GB) is unnecessary and the seed's unpacked bases are
never read at all (~13 GB). Not building either saves ~19 GB of disk on hg38; the
runtime RSS reduction comes from avoiding the original `.0123` load (~6.4 GB).
(`--emit-unpacked-ref` overrides this for the **original** index only; the
`.meth` seed never needs one.)

Pass the **output prefix** (not the source FASTA if `-p` relocated it) to `shm --meth` and `mem --meth`; the `.meth` seed index is located automatically.

### `--meth-only` — omit the ordinary FM-index

Requires `--meth`. Writes exactly seven index files: `<prefix>.{amb,ann,pac}` and `<prefix>.meth.{amb,ann,pac,bwt.2bit.64}` (plus applicable sidecars). The original reference is packed without constructing its FM-index. This index supports only methylation alignment; ordinary `mem` fails with rebuild guidance. Combining this option with `--emit-unpacked-ref` is rejected. The doubled seed build still determines the memory budget; minimal output does not lower that preflight requirement.

```bash
bwa-mem3 index --meth --meth-only -p /idx/hg38 ref.fa.gz
bwa-mem3 mem --meth /idx/hg38 R1.fq.gz R2.fq.gz
```

### `--keep-meth-fasta` — retain the converted FASTA

Requires `--meth`. Conversion is always regenerated in a unique scratch directory, never reused by timestamp. With this option it is also copied to `<prefix>.meth.fa` after successful indexing. Scratch selection is `--tmp-dir`, then `BWA_INDEX_TMPDIR`, then `TMPDIR`, then `/tmp`. Allow room for the doubled converted FASTA as well as the index builder's scratch. Conversion scratch is removed on success and handled failures, including lower-level `exit()` calls. SIGKILL, abrupt signals, or machine failure can leave scratch behind; remove abandoned `bwa-meth-*` directories manually.

### `--force` — replace existing index artifacts

Without `--force`, ordinary indexing and `--meth` refuse an existing output artifact before modifying it. This differs from upstream `bwa index`, which overwrites without an overwrite flag. Ordinary indexing checks `<prefix>.{pac,ann,amb,bwt.2bit.64,0123,tsa16}`, including partial indexes. Even with `--force`, source aliases, hard links, symlinks and directories are refused.

Ordinary indexing replaces only the files it writes, and removes an existing `<prefix>.tsa16` (the text-sampled suffix array of the old index, which would describe another text) once the new index is installed; an ordinary build that fails before its install moves keeps the old index and its `.tsa16` (see below for a failure during the moves). It leaves `.alt`, `.hdr`, dictionaries and `.meth.*` files alone. An existing `.0123` is rewritten only with `--emit-unpacked-ref`; use a new prefix, or pass that flag when rebuilding for a consumer that reads `.0123`.

With `--meth`, known index artifacts and relocated `.alt`/`.hdr` outputs may be replaced; conflicting unrelated metadata is rejected. An `.alt` or `.hdr` already at a relocated prefix is deleted and not replaced when the source FASTA has no matching file, which changes ALT-contig handling or the SAM header; move or remove such files before building. Switching between full and minimal output removes stale `.bwt.2bit.64`, `.0123`, and retained `.meth.fa` artifacts as appropriate.

The memory budget (and, for `--meth`, conversion) is checked before replacement begins, as is each contig's length: the `.ann` stores it as a 32-bit integer, so a contig longer than 2,147,483,647 bases is refused, naming the contig, before any output is touched ([#1001](https://github.com/fg-labs/bwa-mem3/pull/1001)). A repeated name and an empty record are refused at the same point. That holds while the FASTA stays unchanged during the build: `--meth` reads it again after removing the existing artifacts, so a FASTA changed after conversion is refused only then, leaving a partial index. A FASTA whose read ends in an error the parser or zlib reports (a FASTQ-style record whose quality is cut short, a read error, a truncated or corrupt gzip stream) is also refused, under the same condition, rather than indexed up to that point. An incomplete header at the very end (a lone `>` with no newline after it) reads as the end of the file, as in upstream, and the contigs before it are indexed; with a newline it is an empty record. Ordinary indexing builds the whole new index, FM index and `.0123` included, in a staging directory beside `<prefix>` and moves it into place only once every file is written ([#979](https://github.com/fg-labs/bwa-mem3/pull/979)), so a `--force` build that fails (a full disk, a missing `--tmp-dir`, an out-of-memory exit) leaves the old index in place and usable. Until those final moves the old and new indexes coexist on disk; allow room for both. The moves are not atomic as a set, but the old `<prefix>.bwt.2bit.64` is removed first and the new one moved in last, so an interruption during them (a signal or a crash) or an error in one of them leaves an index with no `.bwt.2bit.64`, which refuses to load, rather than one that aligns against the old FM index. After such an error `index` says so and keeps the staging directory, which holds the new files not yet moved. A signal or crash during the build can also leave a `<prefix>.tmp*` staging directory behind; remove it. With `--meth`, the existing artifacts are removed once conversion succeeds and the new ones are then written, so a later failure leaves a partial index (with no files from the old build). In either case rerun with `--force` after fixing the cause. Do not rebuild a prefix while another process is reading or modifying it, and drop any staged copy with `shm -d` before rebuilding. The on-disk format is unchanged; existing bwa-mem2 indexes still load as-is, unless a contig name repeats or a contig is longer than 2,147,483,647 bases (see the top of this page).

### `--low-memory` — also write `<idxbase>.tsa16`

After the build, writes `<idxbase>.tsa16`, the text-sampled suffix array that
[`mem --low-memory`](mem.md#--low-memory--the-smallest-memory-index-opt-in) needs,
as [`bwa-mem3 tsa16`](tsa16.md) does for an existing index (2.4 GB on disk for
hg38), with the same worker count as the build. With `--meth` it writes one for each
FM-index the build makes that can hold one: `<idxbase>.tsa16` unless `--meth-only`,
and `<idxbase>.meth.tsa16`. An index where a base occurs 2^32 times or more (any
human-scale `--meth` seed index), or with more than 2^36 rows, cannot have one: the
build skips it with a `[W::]` line and still succeeds (`mem --low-memory` is then
refused for that index); the line says
[what to use instead](mem.md#--low-memory--the-smallest-memory-index-opt-in). If the sidecar step fails for another reason, the index
itself is intact; the error names the `bwa-mem3 tsa16` command that builds the file
alone. Since `tsa16` refuses an index staged in shared memory, and staged indexes are
known by file name, `--low-memory` is refused before anything is written when an
index of the output's file name is staged (`bwa-mem3 shm -l`).

A rebuild with `--force` removes an existing `<idxbase>.tsa16` (and, with `--meth`,
`<idxbase>.meth.tsa16`), so a sidecar of the old reference never survives; without
`--force` an existing one stops the build like any other index output.

## Notes / Gotchas

> **Tip — Index once, align many times**
>
> A standard hg38 index is ~11 GB of index files on disk and takes several
> minutes to build. A `--meth` build adds the seed index on top — the doubled
> seed FM-index (~21 GB) plus its packed `.pac` (~1.6 GB) — for roughly **34 GB**
> of index files (conversion scratch is additional and not retained by default). That is a little
> over double the plain footprint, not triple: by default no unpacked `.0123` is
> built for either index (`--emit-unpacked-ref` adds it for the original only).
> Build once and store on shared storage; all alignment jobs on the same reference
> share the files.
>
> **Note — a default `--meth` index is a superset (unless `--meth-only`)**
>
> `index --meth` writes the normal index at the bare prefix *plus* the `.meth`
> seed index. The bare-prefix index is an ordinary index, so `bwa-mem3 mem ref.fa`
> (without `--meth`) works fine for standard alignment against the same files — no
> separate index directory is needed. Only `--meth` runs use the `.meth` seed
> index.

---

**See also:**
[User Guide — Indexing the reference](../user-guide/indexing.md) ·
[CLI Reference — convert-index](convert-index.md) ·
[CLI Reference — mem](mem.md) ·
[CLI Reference — shm](shm.md) ·
[CLI Reference — re-sa](re-sa.md) ·
[Getting Started — Quick start: methylation alignment](../getting-started/quick-meth.md) ·
[Methylation Reference — Overview](../methylation/overview.md)
