# tsa16

`bwa-mem3 tsa16` builds `<idxbase>.tsa16`, the **text-sampled suffix array** that
[`mem --low-memory`](mem.md#--low-memory--the-smallest-memory-index-opt-in) uses in
place of the index file's row samples: the suffix-array value of every BWT row
whose value is a multiple of 16, with one mark bit per row. It is built from an
existing index by LF walks from every row sample to the next; the index files are
not changed. [`index --low-memory`](index-cmd.md#--low-memory--also-write-idxbasetsa16)
writes the same file at build time.

## Synopsis

```text
{{#include ../../_generated/cli/tsa16.txt}}
```

## Common usage

```bash
bwa-mem3 tsa16 -t 16 /idx/hg38              # writes /idx/hg38.tsa16
bwa-mem3 mem --low-memory -t 16 /idx/hg38 R1.fq.gz R2.fq.gz > out.sam
# a methylation index's seed index needs its own file, when it can hold one
bwa-mem3 tsa16 -t 16 /idx/ecoli.meth
```

The build loads the index in the compact layout with its row samples, walks every
row once in each of two passes, and holds the new samples beside the row samples
until it writes them; on hg38 the file is 2.4 GB.

## Flag reference

### `-t, --threads INT` — worker threads

Worker threads for the LF walks and for reading the index [the host's CPU count].

### `--verify` — check every row before writing

Compares every row's suffix-array value from the new samples against the index's
row samples, and exits 1 without writing on any difference. It walks every row of
the index from the row samples (6.4 billion rows on hg38), so it takes far longer
than the build.

### `--no-write` — build only

Builds (and with `--verify`, checks) without writing the file. Without `--verify`
it only builds and discards the samples, and says so.

## Notes / Gotchas

- The file is tied to its index: its header records the row count, the sentinel row,
  a fingerprint of the `.bwt.2bit.64`'s checkpoints and a hash of the whole
  `<idxbase>.pac` (the reference text the suffix-array values point into).
  `mem --low-memory`, when it loads the index from disk, and `shm --low-memory`, when
  it stages it, refuse a file that does not match (for example one left from another
  reference, even with the same contig sizes and base counts) with an error naming
  this command. A `mem` run that attaches an index already staged in shared memory
  uses the staged samples and does not read this file. `bwa-mem3 re-sa` keeps it
  valid, since it changes only the row samples. A file written by an older format
  version (1, 2 or 3) is refused as unsupported: rebuild it.
- The header records the index files as they were before the index was loaded, and
  they are checked again just before the file is published: if the index is rebuilt
  while `tsa16` builds, nothing is written and the command exits non-zero, asking
  for a rerun. That check and the rename are not atomic with a rebuild: an `index`
  run on the same prefix that replaces the index files between them leaves a file
  built from the old index, which `mem --low-memory` and `shm --low-memory` refuse
  as stale. Rerunning `bwa-mem3 tsa16` repairs it.
- The header holds a checksum of the marks, the values and the header's per-stride
  `--compat=bwa-mem2` thresholds. `mem --low-memory` loading from disk and
  `shm --low-memory` staging verify it while they read the file (with a range check
  of every value), so a corrupted file fails the load rather than moving reads.
  `--verify` checks every row against the row samples when the file is built.
- Without `--verify`, the build still checks the samples before it writes: one
  marked row per sampled value, the sentinel row at 0, and every value in range and
  none twice. Samples that fail come from damaged row samples in the index, and
  nothing is written (an existing file is left as it was). Values that pass but sit
  on the wrong rows take `--verify` to find.
- The write is atomic (an `mkstemp` temporary, then rename). A replaced file keeps
  its mode bits only: the new file belongs to the user (and group) running `tsa16`,
  without the old one's owner, group or ACL. A new one gets the permissions a plain
  create would give.
- An index staged in shared memory must be dropped first (`bwa-mem3 shm -d`, which
  drops every staged index). Staged indexes are known by file name, so a staged
  index of the same name in another directory is refused too; `index --low-memory`
  refuses such a prefix before it writes any index file.
- An index of more than 2^36 rows, or one where a base occurs 2^32 times or more,
  is refused before it is loaded. The `--meth` seed index of a human-scale genome is
  such an index (its A and T counts are above 2^32), so `mem --meth --low-memory` is
  not available for it. The error says
  [what to use instead](mem.md#--low-memory--the-smallest-memory-index-opt-in).
