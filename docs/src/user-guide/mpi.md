# Aligning one run on several nodes (MPI)

> **Experimental.** `bwa-mem3.mpi` has been tested on one host only, with 1 to
> 4 ranks (see [What is tested](#what-is-tested)). It has not yet been run
> across nodes, on a network file system, or under Slurm. Expect rough edges,
> and report what you find.

`bwa-mem3.mpi` is `bwa-mem3 mem` for a cluster: one alignment run, its batches
spread over several MPI processes ("ranks"), usually one per node, each with
its own copy of the index and its own `-t` threads. The output is the output of
a single `bwa-mem3 mem` run with the same `-t` and `-K`, byte for byte, apart
from the `@PG` line (whose `CL:` field records the command line). Modes that
cannot promise that are refused on more than one rank, among them `--fast` on two
files of mates without `-I` or `--insert-size-file`; see
[What is the same as a single process](#what-is-the-same-as-a-single-process).
That identity has been checked on a synthetic
fixture, all ranks on one host, on Linux x86_64 (AVX2 tier) and macOS arm64
(NEON tier); see [What is tested](#what-is-tested).

Use it when one sample is too large for one node's time budget. For many
samples, running one ordinary `bwa-mem3` per sample is simpler and wastes
nothing (see [Multi-sample workflows](../best-practices/multi-sample.md)).

## Building

`bwa-mem3.mpi` is a second executable built from the same tree. The ordinary
`bwa-mem3` never links MPI, and release builds (bioconda, the GitHub release
binaries) do not include `bwa-mem3.mpi`: MPI libraries are specific to each
cluster, so build it there, against the cluster's MPI.

```bash
make                 # bwa-mem3, plus bwa-mem3.mpi when `mpicc` is on PATH and works
make USE_MPI=1       # the same, but fail if no MPI is found
make USE_MPI=0       # never build bwa-mem3.mpi
make USE_MPI=1 MPICC=/opt/openmpi/bin/mpicc     # a specific MPI
```

The build asks the MPI compiler wrapper for its flags only (Open MPI's
`--showme`, MPICH's `-compile_info` and `-link_info`); it compiles with its own
compiler and flags, so the two executables differ only in the MPI driver. Set
`MPI_CPPFLAGS` and `MPI_LIBS` to give the flags yourself. Open MPI and MPICH
(and the MPIs derived from MPICH) are supported. A plain `make` first checks
that the flags build a small MPI program, and skips `bwa-mem3.mpi` with a note
when they do not; `make USE_MPI=1` builds it regardless and shows the error.
`bwa-mem3.mpi version` includes an `MPI:` line naming the library it was built
against.

## Launching

Every rank loads the index and runs with the `-t` you give, so give each rank a
node (or a share of one) and keep the launcher from binding it to one core:

```bash
# Open MPI: 4 nodes, one rank each, 32 threads per rank
mpirun -np 4 --map-by ppr:1:node --bind-to none \
    bwa-mem3.mpi mem -t 32 -K 100000000 -o sample.sam ref.fa r1.fq.gz r2.fq.gz

# MPICH (Hydra)
mpiexec -n 4 -ppn 1 -bind-to none \
    bwa-mem3.mpi mem -t 32 -K 100000000 -o sample.sam ref.fa r1.fq.gz r2.fq.gz

# Slurm
srun --nodes=4 --ntasks-per-node=1 --cpus-per-task=32 --kill-on-bad-exit=1 \
    bwa-mem3.mpi mem -t 32 -K 100000000 -o sample.sam ref.fa r1.fq.gz r2.fq.gz
```

Launch `bwa-mem3.mpi` with the `mpirun` or `mpiexec` of the MPI library it was
built with (`bwa-mem3.mpi version` names it). A launcher from another library
starts the processes, but each comes up as a rank 0 of 1 and would align the
whole input alone. When MPI sees one rank but the launcher's own variable says
it started more (`PMI_SIZE` from Hydra, the launcher of MPICH and Intel MPI,
`OMPI_COMM_WORLD_SIZE` from Open MPI, `MV2_COMM_WORLD_SIZE` from another
MPICH-derived library),
each process stops with status 1 before it opens the output:

```text
ERROR: the launcher started 4 processes (PMI_SIZE=4), but the MPI library sees this one alone: the launcher does not match the MPI library bwa-mem3.mpi was built with (`bwa-mem3.mpi version` names it); launch it with that library's mpirun or mpiexec
```

A launcher that sets none of these (Slurm's `srun`, for one) cannot be
checked this way.

On Linux, rank 0 warns (`[W::mpi] ... fewer CPUs than -t ...`) when a rank may
run on fewer CPUs than `-t`, which is what a launcher's default core binding
does.

**Give `-K`.** Without it the batch size is `-t` times the per-thread chunk,
and every rank must agree on it. With `-K` the output also does not depend on
`-t` (see [Threading → Memory use](threading.md#memory-use)).

**Start every rank alike.** Rank 0 finds the batch borders and every rank
aligns its batches with its own settings, so all ranks must run the same
`bwa-mem3.mpi` version with the same command line, the same word size and byte
order, and the same bwa-mem3 environment variables (`BWA_MEM3_*`, `BWAMEM3_*`
and `BWA3_*`, apart from the `BWA_MEM3_MPI_*` settings below), with
`POSIXLY_CORRECT` set on all of them or on none (it changes which arguments
the option parser reads as options); each rank
compares these with rank 0's at the start, before it loads the index. Once the
index is loaded they compare the batch size, `-t`, the alignment flags, the
insert sizes given (`-I`, or what each read from its `--insert-size-file`) and the
reference: the SAM header and a hash of the loaded contig names, annotations
(`-V`), which contigs are ALT contigs, contig lengths and positions, packed
sequence and runs of `N`, plus where each ALT contig maps on the primary
assembly (`--alt-project`, after any `--alt-project-exclude-bed`). A supplied
`-H` header cannot hide these differences. The seed index built from that
reference (`<idxbase>.bwt.2bit.64`) is compared by its size, sentinel position,
cumulative nucleotide counts and suffix-array values at a few fixed rows.
This catches some stale indexes, not every difference in unsampled data; it
is not a full integrity check. The validation walks reject cycles and
out-of-range rows rather than waiting indefinitely on a corrupt index.
A valid walk can still take up to the index's row count. A difference stops
the run before any batch is aligned and before the output is opened, so an existing `-o` file or standard
output is left as it was, with a message naming it:

```text
ERROR: rank 1 was not started as rank 0 was, so its batches could be aligned differently: index_hash: this process has 5c1f0e9a7d3b2a41, rank 0 has 0b8e7c4d2f61a953
```

Launchers do not always forward the environment to other nodes: forward any
bwa-mem3 variable you set (Open MPI: `-x BWA_MEM3_CHUNK_CAP`), or the run
stops as above, naming the variable (`environment: item 1: this process has
nothing, rank 0 has BWA_MEM3_CHUNK_CAP=100000`).

Rank 0 can align batches like any other rank. During startup, every rank's
first request is forwarded before any repeat request. With at least as many
batches as ranks, each rank therefore gets a batch; a shorter input uses
only as many distinct ranks as it has batches. Empty input also terminates.
After this first round, requests follow the coordinator's ordinary order.

## What is the same as a single process

The run's batches are the batches a single `bwa-mem3 mem` reads, cut at the same
reads; each batch is aligned whole by one rank, with its reads numbered from
the batch's place in the whole input (equal-score placements are broken by a
hash of that number; under `-p` it is the read's pair or lone read that is
numbered, as in a single process, and `--compat` numbers as the upstream does), and its SAM text is written at the offset the earlier
batches give it. So for the same `-t` and `-K` the records, their order and the
header are those of a single process, whatever the number of ranks
(checked as [What is tested](#what-is-tested)
describes: a synthetic fixture, one host, Linux x86_64 at the AVX2 tier and
macOS arm64 at the NEON tier).

Refused on more than one rank, with an error from rank 0 before the index is
loaded:

- `--bam`, `--meth`, `--fastq-list`, `--legacy-reader`, and (in profiling
  builds) `--profile`. On one rank they run as an ordinary single process.
- `--fast` on two files of mates without `-I` or `--insert-size-file`. Its
  mate-concordant chain cap takes its window from the insert-size estimate of
  the previous batch, and a rank only sees its own batches, so the output could
  differ from a single process's
  ([#871](https://github.com/fg-labs/bwa-mem3/issues/871)). Set `-I` or
  `--insert-size-file` (`bwa-mem3 pestat` writes one), or run on one rank.
  The same goes for `--extend-mate-concordant` without a value together with
  `--max-extend-chains`. Not affected: single-end input, `-p` input (which
  does not carry the estimate), and `--fast` with the cap off
  (`--max-extend-chains 0`) or a fixed window (`--extend-mate-concordant=INT`).

Input a single process refuses is refused with the same message: SAM, BAM or
CRAM, two files with different numbers of reads, or a malformed or truncated
record. The run then stops as in [Messages and failures](#messages-and-failures),
and a temporary `-o` file is discarded.

Input with lines other than records between records (lines a single reader
skips) is rejected with an error when a batch border falls just before such a
line.

## Input

The input formats are those `bwa-mem3 mem` reads: plain, gzip and BGZF FASTQ
or FASTA, standard input (`-`) and `<cmd`. Not every input a single process
accepts is accepted here: lines other than records at a batch border are
refused (see [What is the same as a single process](#what-is-the-same-as-a-single-process)),
and standard input depends on the launcher, which forwards it to rank 0 and
may not keep up with a large one (below). Rank 0
scans the input once to find the batch borders, with the same parser the
aligner uses. How a rank then gets a batch's reads depends on the input:

- **An uncompressed or BGZF file** (a regular file, named by a path): every
  rank opens the file itself, and rank 0 tells it where the batch is and the
  CRC-32 of its decompressed bytes. Every rank, including rank 0, checks the
  bytes it reads against that checksum before finishing the batch. For BGZF
  (what `bgzip` writes) rank 0 finds the BGZF block that holds the batch's
  start from the blocks' headers, and the rank decompresses from that block
  on. The file must be on a file system every node sees, at the same path (a
  relative path is taken from each rank's working directory), and it must not
  change during the run. Rank 0 reads the input again on a separate thread to
  compute these checksums, decompressing BGZF ranges there; it also reads the
  batches it aligns itself.
- **An ordinary gzip file with a checkpoint index:** every rank opens the
  compressed source, and rank 0 sends each batch's restart point and used
  dictionary (at most 32 KiB), not its text. Rank 0 alone loads the sidecar;
  peers do not need it. Every rank, including rank 0, still checks the CRC-32
  of the batch's decompressed bytes. See [Indexed gzip](#indexed-gzip).
- **Anything else** (ordinary gzip without an index, standard input, `<cmd`, a
  URL): rank 0 sends each batch's text to the rank that aligns it. Ordinary
  gzip needs a reusable checkpoint to restart inside a compressed stream;
  create one explicitly as below, or recompress with `bgzip` (`zcat
  reads.fq.gz | bgzip -@ 8 > reads.fq.bgz`) to let the ranks read directly.
  A file is BGZF when its first gzip member is a BGZF block (a `BC` subfield
  in its extra field, also after another subfield); rank 0 checks that
  member's whole header before the other ranks are asked to open the file, so
  gzip whose extra field holds other subfields only is ordinary gzip.

At the start rank 0 says which it chose for each input, and why it sends one:

```text
[M::mpi] input 1 (r1.fq.bgz): read directly by every rank (BGZF)
[M::mpi] input 2 (r2.fq.gz): fed by rank 0 (gzip has no checkpoint index; build one with bwa-mem3 gzip-index)
```

and, for an ordinary gzip file with a sidecar, which sidecar it loaded:

```text
[M::mpi] input 1 (r1.fq.gz): read directly by every rank (indexed gzip)
[M::mpi] gzip index for input 1: r1.fq.gz.bwa-mem3.gzi
```

A file can start with BGZF blocks and go on with a gzip member that is not a
BGZF block: `cat` of a `bgzip` and a `gzip` file, or a member whose header has
a file name, a comment or a header checksum, or whose extra field is not a
list of whole subfields. `bwa-mem3 mem` reads such a file block by block up to
that member and with its gzip decoder from there on, and a run reads the same
bytes: the ranks read directly up to that member, and the gzip tail after the
BGZF blocks is fed by rank 0, which warns once for each such input, at any
verbosity, and at `-v 4` also says where the block map ends and why:

```text
[W::mpi] input 1 (r1.fq.gz): the ranks read only its first 261120 bytes of text themselves, up to where its BGZF blocks end; rank 0 decompresses and sends the rest, which can limit the speed of the run (recompress the file with bgzip to avoid that)
[M::mpi] input 1 (r1.fq.gz): its BGZF block map ends at byte 41380 of the file (a gzip member that is not a BGZF block), 261120 bytes into its text; rank 0 feeds the batches that start from there on, and the reader reads on through its gzip decoder, so the run stops there only if that cannot read the member
```

A member that the gzip decoder cannot read (one with a reserved header flag,
or damaged data) stops the run with the reader's error, as it stops
`bwa-mem3 mem`.

When a rank cannot open an input it would read itself, or finds it of another
size than rank 0 does, the run stops before opening the output or writing its
header (and ends any `<cmd` input rank 0 has started), naming the inputs the
rank cannot read:

```text
ERROR: rank 2 cannot read its batches of the input itself: input 1 (`r1.fq'): No such file or directory; set BWA_MEM3_MPI_INPUT=fed to have rank 0 send them
```

A rank whose copy has the same size but other content (a stale copy, another
sample) stops the run at the first batch whose checksum differs, before that
batch is written. BGZF block checksums and gzip member trailers alone cannot
catch this: two files can both be valid while holding different reads. The one exception
is the input's last batch of read 2, when the reader stops before the end of
its range (read 1 ended first): the rest of that range is then checked when the
rank's pipeline ends. A mismatch there still fails the run: a temporary `-o`
file is discarded, leaving the destination unchanged, but a stream may already
contain that batch's records:

```text
[rank 1] ERROR: read_source: the bytes of file segment 1 (124400 bytes at offset 0) are not the ones it was made from (CRC-32 1f2e3d4c, expected 5a6b7c8d): the file differs from the one the batch was found in
```

`BWA_MEM3_MPI_INPUT=fed` makes rank 0 send the text of every input, for nodes
that do not share the file. The output is the same either way.

A `<cmd` input whose command fails (`ERROR: input command ... exited with status ...`) stops
the run. A temporary `-o` file is discarded, leaving the destination unchanged;
a stream may already contain partial output. A single process writes what it
read and then exits with status 1.

Rank 0 starts a `<cmd` input with `fork()`. An MPI library running over
libfabric's EFA provider aborts the run there unless `RDMAV_FORK_SAFE` is set
(its message names the variable), and transports over InfiniBand verbs need the
same variable to fork safely. Set `RDMAV_FORK_SAFE=1` for such runs (it makes
memory registration slower), or, on a host with no EFA device, exclude that
provider with `FI_PROVIDER=^efa`. A file or standard input starts no command.

Standard input reaches rank 0 through the launcher. Rank 0 stops reading while
its window of scanned batches waits for ranks to take them, so a large input on
standard input relies on the launcher to wait as well. Hydra, the launcher of
MPICH (and of the MPI libraries built on it, such as Intel MPI's
`mpiexec.hydra`), does not: it aborts the run once rank 0 falls one pipe buffer
behind, with `process reading stdin too slowly; can't keep up` or (as MPICH 4.0
on Ubuntu 22.04 does) only `error writing to control socket` and a broken pipe.
The `-o`
destination is left as it was (the ranks are killed before the temporary file
is renamed, so that file may be left beside it); output to a stream may be
partial. Under such a launcher give the input as a file, a FIFO path or
`<cmd`, which rank 0 opens itself. Open MPI's launcher waits for rank 0, and CI
runs a large standard input under it on Linux.

Rank 0's reading is serial: one thread reads, decompresses and finds the
records of every input. It can bound how fast the ranks together align, so rank
0 reports its rate at the end (at the default `-v 3`; a lower `-v` omits it):

```text
[M::mpi] rank 0 scanned 100000000 reads in 120 batches in 85.31 s of reading (1172195 reads/s)
```

### Indexed gzip

Create the index once, before alignment; `mem` never builds one implicitly:

```bash
bwa-mem3 gzip-index r1.fq.gz
bwa-mem3 gzip-index r2.fq.gz
mpirun -np 4 --bind-to none bwa-mem3.mpi mem -t 32 -K 100000000 \
    -o sample.sam ref.fa r1.fq.gz r2.fq.gz
```

Both executables provide `gzip-index` (see [gzip-index](../cli/gzip-index.md)
for its options and rules); it does not use MPI. It checks every member of
the file and writes `INPUT.bwa-mem3.gzi` atomically, with checkpoints about
every 16 MiB of text by default (`-s`).

Use `-o PATH` for a custom sidecar, and select it on rank 0:

```bash
bwa-mem3 gzip-index -s 8388608 -o reads-1.gzi r1.fq.gz
BWA_MEM3_MPI_GZIP_INDEX1=reads-1.gzi mpirun -np 4 --bind-to none \
    bwa-mem3.mpi mem -t 32 -K 100000000 -o sample.sam ref.fa r1.fq.gz r2.fq.gz
```

`BWA_MEM3_MPI_GZIP_INDEX1` and `BWA_MEM3_MPI_GZIP_INDEX2` select the sidecars
for the first and second physical input files. Their paths are resolved on
rank 0 only and need not exist on other nodes. They are not compared as
alignment settings at startup: rank 0's chosen mode and checkpoints are
sent to every rank. Each input can independently be indexed gzip, plain,
BGZF or fed text. A file that starts with BGZF retains the BGZF route, even
if followed by ordinary gzip members; these selectors apply only to inputs
initially detected as ordinary gzip.

Without an override, an absent default sidecar (or one whose name would be
too long for the file system) means fed text. A present but
unreadable, malformed or stale sidecar is an error with a rebuild/fed hint,
not a silent fallback. An explicit missing or empty selector is also an
error, as is a selector for plain/BGZF/stream input or for absent input 2.
`BWA_MEM3_MPI_INPUT=fed` overrides all of this: it neither discovers indices
nor validates selectors, so it also bypasses a broken sidecar.

Loading an index checks the CRC-32 and Adler-32 of the whole compressed
source, adding a full compressed-file read on rank 0 before scanning. Both are
needed: a stored (uncompressed) gzip member edited in place with its trailer
rewritten keeps the file's CRC-32. These checksums detect accidental changes;
they are not authentication. A sidecar damaged on disk or in transit fails
its own CRC-32. One altered deliberately, with that CRC recomputed, could
point the ranks at the wrong bytes, and the batch checksum would not catch it:
rank 0 computes it from the same restart. Such a batch is still refused when
it no longer starts at a record or its read count or first and last read names
differ from rank 0's scan, but that is not guaranteed, so use sidecars from
the same trusted place as the inputs. Inputs must remain unchanged during the
run; a change of permissions, owner or links alone does not count. Rank 0 still scans all records and separately re-inflates each indexed
batch from its selected restart to hash its decompressed bytes. Each aligning
rank also inflates its range, including the prefix from its restart. A partial
range does not check later gzip trailers, so the per-batch expected-byte CRC
is required even when each gzip member has a valid trailer.

This saves sending batch text; it does not remove scanning, decompression
or checksum work. No multi-node throughput benefit has been measured. Choose
spacing with that extra restart work and root memory in mind: the loaded
index retains small metadata plus up to 32 KiB of used dictionary per
checkpoint, including metadata for every member start. Dictionaries for
outstanding batches share the existing bounded batch window. The sidecar's
versioned little-endian format is independent of host word size and byte
order; rebuild it if the source or supported format changes.

## Output

- **`-o` a regular file (or a new one):** every rank writes its batches into a
  temporary file next to it, `<out>.mpi-tmp.<pid>.<nonce>`, and rank 0 renames
  it to `<out>` once every rank has closed its part without an error. Rank 0
  generates a fresh, unpredictable 256-bit nonce for each run and shares the
  chosen name with every rank. If that name exceeds the file system's limits,
  the same directory's shorter `bwa-mem3.mpi-tmp.<pid>.<nonce>` is used instead,
  keeping the nonce; a preexisting temporary name is refused with exclusive
  creation, never overwritten. A run that fails before the rename leaves
  `<out>` as it was. A rank that fails removes the temporary file before
  ending the job: rank 0, or any rank that shares the file, kept a descriptor
  of it for its cleanup, and has not yet closed its part of it without an
  error (a rank whose own flush or close fails still does), so the file goes
  even under a launcher that ends rank 0 with `SIGKILL` (MPICH's Hydra does).
  A peer that could not keep that descriptor (none left) leaves the removal to
  rank 0. Rank 0 needs its descriptor: if it cannot keep one when it creates
  the temporary file (the process is at its descriptor limit), it removes the
  file and refuses the run (`cannot keep a descriptor of ...`), whatever the
  input mode; free a descriptor or raise the limit (`ulimit -n`). Cleanup retains a descriptor to prevent
  inode reuse and checks the pathname's device and inode before unlinking it;
  a replacement already present at that check is left alone. The random nonce
  makes name reuse by cooperating jobs negligibly likely, even when their
  rank-0 PIDs agree across hosts. The check and unlink are not atomic: this
  does not protect against arbitrary external renames or replacements between
  them. Signal and exit cleanup generates no names or entropy, allocates no
  memory, takes no locks, and performs no waits. When rank 0 writes the whole output (below), only
  rank 0 removes it; then, and when the launcher or a scheduler kills the job
  outright with no rank failing first, the temporary file can be left. A rank
  can still fail after rank 0 has renamed the finished file into place and
  before the job ends, so a run that exits with an error may leave the new,
  complete `<out>`; `<out>` is never partial. The temporary file is readable
  and writable by its owner only until the rename, which then gives `<out>`
  the mode a single process leaves: an existing `<out>`'s own mode, or for a
  new one the default (`umask`). An existing `<out>` is still replaced, not
  rewritten in place: the new file belongs to the user who ran the job, keeps
  the old one's group when that user is in it, and does not keep the old
  one's ACLs, nor (on Linux) take an access ACL from its directory's default
  ACL; other hard links to the old one keep the old contents. If this
  user is not in the old group, the new file keeps the group it was created
  with; when the old mode would then give that group access it gives no one
  else, the run is refused instead and `<out>` is left as it was. The final
  mode is set on the temporary file just before the rename. Each rank writes
  only whole aligned blocks of its batches (`BWA_MEM3_MPI_OUT_BLOCK`, 1 MiB by
  default); the partial block at each end of a batch
  goes to rank 0, which writes it, so no block of the file is written by two
  nodes. Each peer must open rank 0's actual file as a regular file (not a
  same-named file of its own node, a FIFO, a device or a symbolic link). After
  every peer has opened it, rank 0 writes a fresh marker for this run and
  flushes it to storage, and each peer reads the marker through the file it
  opened before any rank writes output; then rank 0 removes the marker and
  writes the SAM header. A path not yet visible is retried for up to 10 s, and
  so is a marker not yet visible: before each retry the peer opens the path
  again, which makes a network file system client (NFS's close-to-open
  consistency) fetch the file's current size. If a peer still cannot verify
  the file, rank 0 writes the whole output itself, still under the temporary
  name and followed by the same rename; the output is the same either way:

  ```text
  [W::mpi] 1 of 4 ranks could not verify the shared output file out.sam.mpi-tmp.4242.<nonce> (rank 3: cannot open it: No such file or directory); rank 0 writes the whole output
  ```

  The reason is `not a regular file`, `the path is a symbolic link`, `a
  different file with the same name, or not yet visible`, or the system's
  error.

  On a network file system, peers write their own blocks only when that
  revalidation shows them rank 0's marker; otherwise the run falls back to
  rank 0 as above. This has been tested on one host only, not across nodes.
  If rank 0 itself cannot write or flush the marker, it says so and writes the
  whole output:

  ```text
  [W::mpi] cannot write the output identity marker to out.sam.mpi-tmp.4242.<nonce>: <error>; rank 0 writes the whole output
  ```

- **Anything else** (standard output, a FIFO, a device, a symbolic link, or an
  existing file in a directory rank 0 may not write): rank 0 opens it as a
  single process would and writes it,
  asking each batch's rank for its text in turn. All output then passes through
  rank 0.

Nothing is opened or written until every rank has agreed to the run (see
[Launching](#launching)). An `-o` file that rank 0 may not create or write is
refused, as a single process refuses it.

The marker detects accidental same-name/different-file configurations; it is
not authentication of hostile nodes. Inputs, index files, the output directory
and the run's temporary pathname must not be modified or replaced while the
job runs. Retaining verified descriptors protects the shared-file check, not
concurrent external replacement of the pathname used by final rename or
failure cleanup.

At the start (at the default `-v 3`) rank 0 says how the output is written and
which settings are in force:

```text
[M::mpi] 4 ranks; every rank writes its batches to out.sam.mpi-tmp.4242.<nonce>, renamed to out.sam at the end; window 10 batches; output block 1048576 bytes; fsync off
```

## Memory

Each rank holds the index and one batch's working set, as a single process
does, plus the SAM text of the batches it has aligned but not yet written: a
batch is written only once the lengths of all earlier batches are known. Rank 0
stops handing out batches when a window of them (by default `2 × ranks + 2`) is
outstanding, which bounds that. For an input it sends, rank 0 also holds the
text of the batches it has read and not yet handed out (up to the same window);
for an input every rank reads itself, it holds no batch text. Indexed gzip
adds the root-owned checkpoint table described above. For a BGZF input rank 0
also keeps where each BGZF block starts, from the block it last handed out up
to the one it is reading, a few bytes per 64 KiB block. The text queues and
rolling BGZF map scale with the batch size, so `-K` controls those; the loaded
gzip checkpoint table does not. At `-t 192` without `-K` a batch is about
1.9 Gbases, several GB of SAM text.

## Settings

These are read on rank 0, which passes them on, so they need not be forwarded
to the other nodes. Malformed numeric/input-mode values warn and use their
defaults; malformed or inapplicable gzip index selectors are errors, unless
forced fed bypasses them.

| Variable | Default | Meaning |
|---|---|---|
| `BWA_MEM3_MPI_OUT_BLOCK` | 1048576 | the block size of the rule above (a power of two, 65536 to 67108864); use the file system's block or stripe size |
| `BWA_MEM3_MPI_WINDOW` | `2 × ranks + 2` | batches handed out and not yet written, at most (1 to 1048576). Lower it to hold less SAM and input text (see [Memory](#memory)); a window below the number of ranks leaves ranks idle |
| `BWA_MEM3_MPI_FSYNC` | 0 | 1: every rank flushes a regular output file to stable storage before closing it, so a write error a network file system reports only then is caught (a FIFO, a device or standard output is not flushed) |
| `BWA_MEM3_MPI_GZIP_INDEX1` | `INPUT1.bwa-mem3.gzi` | rank-0-side index path for ordinary gzip input 1; an explicit path is required to be valid |
| `BWA_MEM3_MPI_GZIP_INDEX2` | `INPUT2.bwa-mem3.gzi` | the same for physical input 2; without input 2, setting this is an error unless forced fed |
| `BWA_MEM3_MPI_INPUT` | `auto` | `auto`: every rank reads its batches of a plain, BGZF or indexed gzip file itself (see [Input](#input)); `fed`: rank 0 sends the text of every input |

## Messages and failures

Only rank 0's standard error is printed in full: its banner, progress lines and
warnings are the run's. The other ranks print only their errors, prefixed with
the rank (`[rank 3] ...`), each with the hint lines that follow it; each
holds the rest in an unlinked file in `$TMPDIR` (or `/tmp`), and a rank that
can make that file in neither stops the run with its error. At the end
rank 0 prints a line per rank (at the default `-v 3`; a lower `-v` omits it):
It also reports how many bytes of input text rank 0 sent to other ranks
(0 when they read every input themselves).

```text
[M::mpi] rank 0 sent 0 bytes of input text to the other ranks
[M::mpi] rank 1 of 4 aligned 30 batches; wrote 401653760 bytes itself and 1863452 through rank 0
```

At `-v 4` it also prints, per rank, the largest single piece of a batch's text
that rank sent to rank 0 to write (`[M::mpi] rank 1 largest fragment 524288
bytes`).

A run refused at the start (see [Launching](#launching)) ends on every rank
with status 1. A rank that fails otherwise ends the whole job (`MPI_Abort`),
and the exit status is non-zero. Under Slurm give `srun --kill-on-bad-exit=1`
so that the other ranks are ended too. When rank 0 is killed outright
(`SIGKILL`) the temporary output file may be left behind.

## What is tested

The regression `test/regression/mpi_identity.sh` (`make test-mpi`, with
`MPIRUN` and `MPIRUN_FLAGS` naming the launcher and its flags, plus `MPICC`
and `CXX` naming the compilers for test-only probes) compares
`bwa-mem3.mpi` on 1 to 4 ranks with `bwa-mem3` built from the same tree, on a
synthetic fixture whose equal-score placements make a misnumbered read
visible: paired, interleaved (also with reads that have no mate), single-end and FASTA input; plain and BGZF
(direct or forced fed), ordinary gzip with and without checkpoint indices,
mixed, BGZF blocks followed by a plain gzip member (read directly up to it and
fed after it, with one warning per input at any verbosity), two BGZF files
joined with a reserved header flag on the second's first block (stopping the
run with the reader's error, as it stops one process), `<cmd`, a FIFO and
standard input (a small input on every launcher that forwards it, a large
one only where the launcher has flow control); a rank whose plain input is
missing, smaller, larger, non-regular, or the same size with different
content; a rank that cannot open a BGZF input, or whose same-size BGZF copy
has other content; batches and texts over one 16 MiB message; `-o` to a new
and to an existing file, a long destination name (still failure-atomic, with
file and symbolic-link collisions at both normal and compact nonce-bearing temporary names refused), a
FIFO, a symbolic link and `/dev/stdout`, standard output, 64 KiB blocks, a
window of one batch, a rank that cannot see the `-o` file, a node-local file
of the same name (a regular file with the same SAM header, a FIFO, a symbolic
link), also when only one of two peers has one; ranks with different contig
names, annotations, ALT contigs or ALT mappings behind the same `-H` header, or
with the reference's bytes reordered, are refused, and the same configuration
on every rank runs; every batch read in slices; `--compat=bwa-mem2`; real `gzip-index` dispatch in both binaries, custom
sidecar paths, rank-0-only sidecars, an absent default, invalid or stale
sidecars and forced-fed bypass, indexed batches that send no text, and a
same-size changed gzip file that fails the decompressed batch checksum; and the
refusals above, which leave the output as it was, including a launch whose
launcher says it started more processes than MPI sees. CI runs it
on Linux x86_64 (AVX2 tier) with Open MPI (Ubuntu 24.04's packages) and with
MPICH (Ubuntu 22.04's, run with `RDMAV_FORK_SAFE=1`, as its libfabric loads
the EFA provider; its Hydra launcher skips the large standard-input leg), all ranks on one host; it has also been run on macOS arm64 (NEON tier) with Open MPI. Multi-node
runs and their throughput have not been measured.
