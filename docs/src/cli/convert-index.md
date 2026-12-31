# convert-index

`bwa-mem3 convert-index` writes the bwa-mem3 index of a reference from an index
that the original `bwa index` already built, without the FASTA and without
sorting the reference again. Added in
[#1049](https://github.com/fg-labs/bwa-mem3/pull/1049).

`bwa` and bwa-mem3 index the same text, the packed reference followed by its
reverse complement, so they hold the same Burrows-Wheeler transform in two
layouts. The command rewrites the `.bwt` in bwa-mem3's layout and computes the
suffix-array samples that `bwa` does not store (it keeps one row in 32, bwa-mem3
one in 8 by default).

## Synopsis

```text
{{#include ../../_generated/cli/convert-index.txt}}
```

## Common usage

```bash
ls ref.fa.*      # ref.fa.amb ref.fa.ann ref.fa.bwt ref.fa.pac ref.fa.sa
bwa-mem3 convert-index -t 16 ref.fa          # adds ref.fa.bwt.2bit.64
bwa-mem3 mem -t 16 ref.fa R1.fq R2.fq > out.sam
```

If the `bwa` index is in a directory you cannot write to, link its files into
one you can, and convert there:

```bash
# BWA_INDEX_DIR: the absolute path of the directory that holds the bwa index
mkdir idx && ln -s "$BWA_INDEX_DIR"/ref.fa.{amb,ann,bwt,pac,sa} idx/
[ ! -e "$BWA_INDEX_DIR"/ref.fa.alt ] || ln -s "$BWA_INDEX_DIR"/ref.fa.alt idx/
bwa-mem3 convert-index idx/ref.fa
```

`convert-index` does not read the `.alt` file, but `mem` does: without it, `mem`
treats ALT contigs as primary ones, which can change its records. Link a
`ref.fa.hdr` or `ref.dict` header file too if `mem` should take its header lines
from it.

## Flag reference

### `-u INT` — SA sample rate

Stores one suffix-array row in `1 << INT`, as
[`index -u`](index-cmd.md#-u-int--sa-sample-rate) does (3). The conversion does
the same number of steps at every rate, but it holds the samples in memory: 5
bytes each, about 4 GB for hg38 at the default and about 32 GB at `-u 0`.

### `-t, --threads INT` — worker threads

Every pass runs in parallel; the output does not depend on the thread count. The
default is the detected core count.

### `--force` — replace an existing index

Without it, an existing `<idxbase>.bwt.2bit.64` is refused. Even with it, the run
is refused if that file is not a regular file (a symbolic link, for example), or if
one of the `bwa` files is a symbolic link to it.

## Cost compared with `index`

| hg19 (6.20 billion rows), `-t 16` | wall | user CPU | peak RSS |
|---|---|---|---|
| `bwa-mem3 index` | 36.8 s | 344 s | 19.4 GB |
| `bwa-mem3 convert-index` (2 runs) | 17.4 and 17.9 s | 147 and 145 s | 9.4 GB |

Apple M3 Ultra (arm64, NEON), Apple clang 21 without PGO; one other
single-threaded job ran during `index`. All three wrote the same bytes. About 4 GB
of the conversion's peak is memory it allocates; the rest is the `bwa` files,
mapped read-only, which the system can drop and read again. The conversion reads
the `.bwt` in random order, so on a host without room to cache it (about 3 GB for a
human genome) it is much slower.

## Notes / Gotchas

> **Note — the output is byte-identical to `index -u`**
>
> For the same `.pac`, the file equals the one `bwa-mem3 index -u INT` writes, by
> construction and on any host. `test/regression/convert_index.sh` checks it
> against bwa on small generated references.
>
> `index` packed a FASTA to the same `.pac` as `bwa index` on every reference
> compared: that test's, on x86-64 Linux (AVX2) and arm64 macOS (NEON), and hg19, on
> arm64 macOS (NEON) only. Whatever is in the `.pac`, the conversion describes that
> file.
>
> **Note — the `.bwt`, `.sa` and `.pac` are checked against each other**
>
> Every base count stored in the `.bwt` is recounted, and the walk that computes
> the samples visits every row, compares the text it spells with the `.pac`, and
> meets every sample in the `.sa`. The header and size of each file, and the length
> byte that ends the `.pac`, are checked too. If any of this disagrees, that is an
> error and nothing is written. Bits that hold no base, such as the padding at the
> end of the `.pac`, are not checked, and do not affect the new file.
>
> The `.ann` and `.amb` get the checks `mem` makes when it loads an index: contig
> names are unique, the contigs tile the reference, and the ambiguous-base runs lie
> inside it in order. They are not compared with the `.pac`, so a valid `.ann` or
> `.amb` from another reference with the same total length and number of contigs is
> accepted.
>
> **Note — the `bwa` index stays usable**
>
> `.pac`, `.ann` and `.amb` are read and not changed, and both indexes share them.
> `bwa-mem3 mem` does not read `.bwt` or `.sa`, so you can delete those two if you
> no longer run `bwa`. A new file has the permission bits of the `.bwt`, plus owner
> read and write; with `--force` it keeps those of the file it replaces.
>
> The index is written to a temporary file and renamed. A run that is killed can
> leave a `<idxbase>.bwt.2bit.64.XXXXXX` file (six random characters), which is
> safe to delete.
>
> **Note — pass the prefix the `bwa` files have**
>
> `bwa index -6` names its files `ref.fa.64.bwt`, `ref.fa.64.pac` and so on. Use
> `ref.fa.64` as `<idxbase>` here and in `mem`.
>
> **Note — a `.tsa16` beside a replaced index**
>
> `--force` leaves an existing [`<idxbase>.tsa16`](tsa16.md) in place. It stays
> valid if the new file has the same BWT and every byte of the `.pac` is the same as
> when it was built. Otherwise `mem --low-memory` refuses it as stale: build it again with
> `bwa-mem3 tsa16`.
>
> **Note — `--meth` still needs `index --meth`**
>
> Methylation alignment uses a second index over a converted reference, which an
> ordinary `bwa index` does not contain.

---

**See also:**
[CLI Reference — index](index-cmd.md) ·
[CLI Reference — re-sa](re-sa.md) ·
[Getting Started — Coming from bwa or bwa-mem2](../getting-started/migrating.md) ·
[User Guide — Indexing the reference](../user-guide/indexing.md)
