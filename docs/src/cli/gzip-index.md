# gzip-index

`bwa-mem3 gzip-index` builds a reusable checkpoint index (a *sidecar*) for an
ordinary gzip read file, so that the ranks of a
[split MPI run](../user-guide/mpi.md#indexed-gzip) can each start reading the
file in the middle, at a checkpoint, instead of having rank 0 decompress all of
it and send them the text. Both `bwa-mem3` and `bwa-mem3.mpi` provide it, and it
does not use MPI. `mem` never builds a sidecar itself; an ordinary
`bwa-mem3 mem` run does not read one.

A BGZF file (what `bgzip` writes) needs no sidecar: its blocks are already
entry points.

## Synopsis

```text
{{#include ../../_generated/cli/gzip-index.txt}}
```

## Common usage

Index a read pair next to the files (writes `r1.fq.gz.bwa-mem3.gzi` and
`r2.fq.gz.bwa-mem3.gzi`), then run the split alignment:

```bash
bwa-mem3 gzip-index r1.fq.gz
bwa-mem3 gzip-index r2.fq.gz
mpirun -np 4 --bind-to none bwa-mem3.mpi mem -t 32 -K 100000000 \
    -o sample.sam ref.fa r1.fq.gz r2.fq.gz
```

Write the sidecar to an explicit path, with checkpoints about every 8 MiB of
text, and name it for the run (rank 0 reads it; see `BWA_MEM3_MPI_GZIP_INDEX1` in the
[MPI settings](../user-guide/mpi.md#settings)):

```bash
bwa-mem3 gzip-index -s 8388608 -o r1.gzi r1.fq.gz
```

## Options

**`-s BYTES`** — the target spacing of checkpoints, in decompressed bytes: a
positive decimal integer (no sign, suffix or hexadecimal), default 16777216
(16 MiB). Checkpoints sit at deflate block boundaries, so the distance between
two can exceed the target by up to a block. Every gzip member start is also a
checkpoint, whatever the spacing. Closer checkpoints mean less to decompress
before a batch's first byte, and a larger sidecar (up to 32 KiB of
decompression history per checkpoint).

**`-o PATH`** — where to write the sidecar, default `INPUT.bwa-mem3.gzi`. It
must not be INPUT itself (or a hard or symbolic link to it).

## Notes

- **INPUT must be a named, regular, local file.** The command refuses `-`, a
  name starting with `<` (a command), a name containing `://` (a URL),
  `/dev/stdin`, `/dev/stdout`, `/dev/stderr`, `/dev/fd/*` and
  `/proc/self/fd/*`, and anything that is not a regular file once opened (a
  FIFO, a directory or a device). `-o` follows the same naming rule.
- **The whole file is checked.** Every gzip member is decompressed and its
  trailer (CRC-32 and size) checked; a truncated or corrupt file fails, and
  the error gives the compressed byte offset of the problem when it is past
  the first byte (a corrupt first header is reported without one). Concatenated members, empty members
  and optional header fields are supported.
- **Writing is atomic.** The sidecar is written to a temporary file in the same
  directory (`<sidecar>.tmp.XXXXXX`, or `bwa-mem3.gzi.tmp.XXXXXX` when that name
  would be too long), flushed, and renamed into place; a failed build leaves an
  existing sidecar as it was, also when a write passes the file-size limit
  (`ulimit -f`). The temporary file is made and renamed within the sidecar's
  directory, so a sidecar path close to the system's path limit still works.
  A sidecar name too long for the file system, or a directory that does not
  exist, is refused before any decompression.
- **Permissions.** A new sidecar gets the mode a plain file created by the user
  would (0666 less the umask); a rebuilt one keeps the mode of the sidecar it
  replaces, including its set-user-ID, set-group-ID and sticky bits where the
  system lets the user set them. Write and search permission on the output
  directory suffice on systems with search-only directory handles. Directory
  syncing after rename is best-effort when read permission and the file system
  allow it; publication does not guarantee persistence across a crash.
- **Sidecars contain raw read history.** Their access permissions are independent
  of the input's: indexing a 0600 input with umask 022 can expose read data in a
  0644 sidecar. Use a private output directory from the start for sensitive
  inputs. For a new sidecar, umask 077 also restricts access; before rebuilding,
  restrict any existing sidecar's mode, which takes precedence over the umask.
  The populated temporary file takes that mode before rename, so a late failure
  can expose its contents too. Protect sidecars and temporary files with the
  same access and retention controls as the input; fed mode does not remove them.
- **A sidecar is tied to its input.** It records the input's size and the CRC-32
  and Adler-32 of its compressed bytes, and is refused if either changes. These
  checksums detect accidental changes, not deliberate tampering. Rebuild the
  sidecar after replacing or editing the input.
- **Exit status.** 0 when the sidecar is written (or `--help`), also when
  closing the input afterwards fails (a warning); 1 on a usage error or any
  failure, with a message on standard error. Nothing is written to
  standard output.

---

**See also:** [Aligning one run on several nodes (MPI)](../user-guide/mpi.md),
[Overview](overview.md).
