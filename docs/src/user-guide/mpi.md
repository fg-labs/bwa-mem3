# Aligning one run on several nodes (MPI)

> **Experimental.** `bwa-mem3.mpi` has been tested on one host only, with 1 to
> 4 ranks (see [What is tested](#what-is-tested)). It has not yet been run
> across nodes, on a network file system, or under Slurm. Expect rough edges,
> and report what you find.

`bwa-mem3.mpi` is `bwa-mem3 mem` for a cluster: one alignment run, its batches
spread over several MPI processes ("ranks"), usually one per node, each with
its own copy of the index and its own `-t` threads. The output is the output of
a single `bwa-mem3 mem` run with the same `-t` and `-K`, byte for byte, apart
from the `@PG` line (whose `CL:` field records the command line), with the
exceptions in [What is the same as a single process](#what-is-the-same-as-a-single-process):
`--fast` on two files of mates without `-I`, for one, may differ, because each
rank keeps its own insert-size estimate. That identity has been checked on a synthetic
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
header are those of a single process, whatever the number of ranks, apart
from the exceptions below (checked as [What is tested](#what-is-tested)
describes: a synthetic fixture, one host, Linux x86_64 at the AVX2 tier and
macOS arm64 at the NEON tier).

Two exceptions:

- **Refused on more than one rank:** `--bam`, `--meth`, `--fastq-list`,
  `--legacy-reader`, and (in profiling builds) `--profile`. On one rank they run as an ordinary single process.
- **Allowed, but the output may differ:** `--fast`, or
  `--extend-mate-concordant` without a value, on two files of mates without
  `-I` or `--insert-size-file` (`-p` input does not carry the estimate).
  Their mate-concordant chain cap takes its window from the insert-size
  estimate of the previous batch, and a rank only sees its own batches. Rank 0
  warns; give `-I` or `--insert-size-file` to make the output the single-process output
  ([#871](https://github.com/fg-labs/bwa-mem3/issues/871)).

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
reads the input once, finds the batch borders with the same parser the aligner
uses, and sends each batch's text to the rank that aligns it. A `<cmd` input
whose command fails (`ERROR: input command ... exited with status ...`) stops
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

## Output

- **`-o` a regular file (or a new one):** every rank writes its batches into a
  temporary file next to it, `<out>.mpi-tmp.<pid>`, and rank 0 renames it to
  `<out>` once every rank has closed its part without an error. If that name
  exceeds the file system's limits, the same directory's shorter
  `bwa-mem3.mpi-tmp.<pid>` is used instead; a preexisting temporary name is
  refused, never overwritten. A run that fails before the rename leaves
  `<out>` as it was. A rank can still fail after rank 0 has renamed the
  finished file into place and before the job ends, so a run that exits with
  an error may leave the new, complete `<out>`; `<out>` is never partial. The
  temporary file is readable and writable by its owner only until the rename,
  which then gives `<out>` the mode a single process leaves: an existing
  `<out>`'s own mode, or for a new one the default (`umask`). An existing
  `<out>` is still replaced, not rewritten in place: the new file belongs to
  the user who ran the job, keeps the old one's group when that user is in
  it, and does not keep the old one's ACLs, nor (on Linux) take an access
  ACL from its directory's default ACL; other hard links to the old one keep
  the old contents. If this user is not in the old group, the new
  file keeps the group it was created with; when the old mode would then give
  that group access it gives no one else, the run is refused instead and
  `<out>` is left as it was. The final mode is set on the temporary file just
  before the rename. Each rank writes only whole aligned blocks of its batches
  (`BWA_MEM3_MPI_OUT_BLOCK`, 1 MiB by default); the partial block at each end of a batch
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
  [W::mpi] 1 of 4 ranks could not verify the shared output file out.sam.mpi-tmp.4242 (rank 3: cannot open it: No such file or directory); rank 0 writes the whole output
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
  [W::mpi] cannot write the output identity marker to out.sam.mpi-tmp.4242: <error>; rank 0 writes the whole output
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
[M::mpi] 4 ranks; every rank writes its batches to out.sam.mpi-tmp.4242, renamed to out.sam at the end; window 10 batches; output block 1048576 bytes; fsync off
```

## Memory

Each rank holds the index and one batch's working set, as a single process
does, plus the SAM text of the batches it has aligned but not yet written: a
batch is written only once the lengths of all earlier batches are known. Rank 0
stops handing out batches when a window of them (by default `2 × ranks + 2`) is
outstanding, which bounds that. Rank 0 also holds the input text of the batches
it has read and not yet handed out (up to the same window). Both scale with the
batch size, so `-K` is the control; at `-t 192` without `-K` a batch is about
1.9 Gbases, several GB of SAM text.

## Settings

These are read on rank 0, which passes them on, so they need not be forwarded
to the other nodes. A malformed value is reported and the default used.

| Variable | Default | Meaning |
|---|---|---|
| `BWA_MEM3_MPI_OUT_BLOCK` | 1048576 | the block size of the rule above (a power of two, 65536 to 67108864); use the file system's block or stripe size |
| `BWA_MEM3_MPI_WINDOW` | `2 × ranks + 2` | batches handed out and not yet written, at most (1 to 1048576). Lower it to hold less SAM and input text (see [Memory](#memory)); a window below the number of ranks leaves ranks idle |
| `BWA_MEM3_MPI_FSYNC` | 0 | 1: every rank flushes a regular output file to stable storage before closing it, so a write error a network file system reports only then is caught (a FIFO, a device or standard output is not flushed) |

## Messages and failures

Only rank 0's standard error is printed in full: its banner, progress lines and
warnings are the run's. The other ranks print only their errors, prefixed with
the rank (`[rank 3] ...`), each with the hint lines that follow it; each
holds the rest in an unlinked file in `$TMPDIR` (or `/tmp`), and a rank that
can make that file in neither stops the run with its error. At the end
rank 0 prints a line per rank (at the default `-v 3`; a lower `-v` omits it):

```text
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
`MPIRUN` and `MPIRUN_FLAGS` naming the launcher and its flags) compares
`bwa-mem3.mpi` on 1 to 4 ranks with `bwa-mem3` built from the same tree, on a
synthetic fixture whose equal-score placements make a misnumbered read
visible: paired, interleaved (also with reads that have no mate), single-end and FASTA input; plain, gzip, mixed,
`<cmd` and standard input (a small input on every launcher that forwards it, a
large one only where the launcher has flow control); batches and texts over one 16 MiB message; `-o` to a
new and to an existing file, a long destination name (still failure-atomic,
with file and symbolic-link collisions at its compact temporary name refused),
a FIFO, a symbolic link and `/dev/stdout`, standard output, 64 KiB blocks, a
window of one batch, a rank that cannot see the `-o` file, a node-local file of
the same name (a regular file with the same SAM header, a FIFO, a symbolic
link), also when only one of two peers has one; ranks with different contig
names, annotations, ALT contigs or ALT mappings behind the same `-H` header, or
with the reference's bytes reordered, are refused, and the same configuration
on every rank runs; every batch read in slices; `--compat=bwa-mem2`; and the
refusals above, which leave the output as it was, including a launch whose
launcher says it started more processes than MPI sees. CI runs it
on Linux x86_64 (AVX2 tier) with Open MPI (Ubuntu 24.04's packages) and with
MPICH (Ubuntu 22.04's, run with `RDMAV_FORK_SAFE=1`, as its libfabric loads
the EFA provider; its Hydra launcher skips the large standard-input leg), all ranks on one host; it has also been run on macOS arm64 (NEON tier) with Open MPI. Multi-node
runs and their throughput have not been measured.
