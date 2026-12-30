# Aligning short reads (mem)

`bwa-mem3 mem` aligns one or two FASTQ files, or a
[CSV list](../cli/mem.md#--fastq-list-file--many-fastqs-each-with-its-own-read-group)
of them, against an indexed reference and writes SAM (default) or BAM (`--bam`) to
stdout. It is a drop-in replacement
for `bwa-mem2 mem` and supports all standard bwa-mem flags.

## Basic usage

**Paired-end:**

```bash
bwa-mem3 mem -t 16 ref.fa R1.fq.gz R2.fq.gz > out.sam
```

**Single-end:**

```bash
bwa-mem3 mem -t 16 ref.fa reads.fq.gz > out.sam
```

**Pipe directly to samtools:**

```bash
bwa-mem3 mem --bam=0 -t 16 ref.fa R1.fq.gz R2.fq.gz \
  | samtools sort -@ 8 -o out.bam -
samtools index out.bam
```

Using `--bam=0` (uncompressed BAM) avoids SAM text formatting on the write side
and SAM parsing on the samtools side, and skips the wasted compression that
`samtools sort` would immediately decompress; the BAM bytes flow between
processes in the pipe.

## Key flags

### Threading: `-t`

```text
-t INT   number of threads [1]
```

Performance scales well through 8–16 threads on most machines. Beyond 32
threads, returns diminish on typical workloads because inter-thread locking
and IO become the bottleneck. See [Threading and resource use](threading.md)
for detailed guidance.

### Read-group header: `-R`

```text
-R STR   read group header line, e.g. '@RG\tID:sample1\tSM:sample1\tLB:lib1\tPL:ILLUMINA'
```

Every production alignment should include a `@RG` header. The ID in the `-R`
string is embedded as an `RG:Z:` tag on every output record.

> **Tip — Escape the tab correctly**
>
> Pass `-R` with a literal `\t` between fields. Most shells require single quotes
> or `$'...'` quoting to prevent interpretation of the backslash:
>
> ```bash
> bwa-mem3 mem -R $'@RG\tID:s1\tSM:sample1' -t 16 ref.fa R1.fq.gz R2.fq.gz
> ```

### Several FASTQs with their own read groups: `--fastq-list`

To align several lanes or libraries into one output, list them in a CSV file with
a read group for each, in place of `-R` and the FASTQ arguments:

```bash
bwa-mem3 mem --bam -t 16 -o out.bam --fastq-list fastq_list.csv ref.fa
```

See [`--fastq-list`](../cli/mem.md#--fastq-list-file--many-fastqs-each-with-its-own-read-group)
for the columns.

### Chunk size: `-K`

```text
-K INT   per-batch target of INT input bases, regardless of -t []
```

`INT` is a target, not a hard delivered-base limit: the reader finishes the
record it is on, so a batch delivers a little more than `INT` bases and never a
partial record or a split pair. `bwa` and `bwa-mem2` behave the same way.

Larger `-K` values increase memory use but can improve throughput on very deep
or very wide batches.

**`-K` is strongly recommended whenever reproducibility matters.** Without it,
the batch size is `chunk_size × -t` (10,000,000 × `-t` by default), so it
*changes with the thread count* — and the batch boundaries are not cosmetic.
`mem_pestat` infers the paired-end insert-size distribution from whatever reads
land in a batch, and those bounds feed pairing, mate rescue and MAPQ. Two runs
of the same input at different `-t` can therefore differ in a small number of
records. This is inherited behaviour, not a bwa-mem3 quirk: `bwa` and
`bwa-mem2` compute the batch size with exactly the same formula, and `-K` exists
in all three precisely to pin it.

Passing `-K` makes output **independent of `-t`**, which is what you want for:

- byte-for-byte comparison against `bwa` or `bwa-mem2` (pass the same `-K` to both),
- regression tests and release gating,
- any pipeline where the thread count varies with the machine it lands on.

```bash
# reproducible regardless of how many threads the host gives us
bwa-mem3 mem -t "$(nproc)" -K 100000000 ref.fa R1.fq R2.fq > out.sam
```

A good starting value is `10000000 × <the -t you would normally use>`, which
reproduces the batching you already get today. `-K` is never overridden by
`--chunk-cap` or `--fast`.

### SAM output control: `-S`, `-P`

```text
-S    skip mate rescue
-P    skip pairing; mate rescue performed unless -S also in use
```

These flags are primarily useful for debugging or non-standard workflows.
Normal paired-end alignments should leave both at their defaults.

## Output modes

### SAM (default)

```bash
bwa-mem3 mem -t 16 ref.fa R1.fq.gz R2.fq.gz > out.sam
```

Plain-text SAM. Suitable for inspection, compatibility testing, and piping to
tools that consume SAM.

### BAM (`--bam=0`)

```bash
bwa-mem3 mem --bam=0 -t 16 ref.fa R1.fq.gz R2.fq.gz > out.bam
```

Writes BAM directly. `--bam=0` is uncompressed BAM, which avoids
double-compression when piping into a downstream sorter and is roughly
10–15% faster end-to-end. Pass `--bam=6` to write a fully compressed BAM if
the output is the final product.

> **Note — --bam=0 is the recommended output mode**
>
> For production pipelines, always use `--bam=0` and pipe to `samtools sort`.
> See [Best Practices: output format](../best-practices/output-format.md) for
> the canonical pipeline.

## Methylation alignment (`--meth`)

Pass `--meth` for bisulfite/RRBS samples. This activates inline C-to-T read
conversion, bwameth.py-compatible flag defaults, and inline BAM post-processing.
See [Quick start: methylation alignment](../getting-started/quick-meth.md) for
the two-command workflow and the [Methylation Reference](../methylation/overview.md)
for full detail.

## Shared-memory index auto-attach

When `bwa-mem3 shm` has staged the index into shared memory, `bwa-mem3 mem`
attaches automatically — no extra flag is required. The shared-memory path
is transparent to users.

## Cross-references

The full flag list is in the [CLI Reference: mem](../cli/mem.md) page.

---

**See also:**
[Output: SAM/BAM, headers, tags](output.md) ·
[Threading and resource use](threading.md) ·
[Best Practices: output format](../best-practices/output-format.md) ·
[CLI Reference: mem](../cli/mem.md) ·
[Methylation Reference: overview](../methylation/overview.md)
