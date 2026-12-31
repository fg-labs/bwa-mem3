# Quick start: shared-memory index

The bwa-mem3 hg38 index is roughly 11 GB on disk and a little less once loaded into RAM
(~9.9 GiB resident: the SA samples' high parts, one byte each on disk, are packed to one
bit in memory). By default, every
`bwa-mem3 mem` invocation reads the index from disk, which can take 30–60 seconds on a spinning
disk and several seconds even on fast NVMe storage. For workloads that align many small samples
in sequence on the same machine, this per-invocation overhead accumulates.

`bwa-mem3 shm` stages the index once into POSIX shared memory. Subsequent `mem` invocations
attach to the in-memory segment instead of reading from disk, reducing per-sample startup time
to near zero.

> **Important — on Linux, mount `/dev/shm` with `huge=advise` first.** On the stock mount the
> segment sits on base pages (typically 4 KB or 64 KB) and alignment uses more CPU than a disk
> load (measured below and in the page linked at the end of this note). `shm` and `mem` usually
> print a `[W::]` warning when this happens, but not at `-v 1` or lower, when `/proc/self/smaps`
> cannot be read, or where the segment cannot be on huge pages; see the conditions at the top of
> [`shm`](../cli/shm.md). Run
> `sudo mount -o remount,huge=advise /dev/shm` (and add `huge=advise` to the `/dev/shm` options in
> `/etc/fstab` to keep it), then stage. An index staged before the remount must be dropped and
> restaged; `bwa-mem3 shm -d` drops **every** staged index, not just that one, so restage each index
> later runs need. See [`shm` → Huge pages](../cli/shm.md#huge-pages-mount-devshm-with-hugeadvise-or-hugewithin_size).

## Stage the index

```bash
bwa-mem3 shm ref.fa
```

This reads the index files from disk and copies them into a POSIX shared-memory segment. The
command returns when staging is complete. The index stays in memory until it is explicitly
dropped or the system is rebooted.

To stage a methylation (`--meth`) index:

```bash
bwa-mem3 shm --meth ref.fa
```

A standard and a methylation index for the same reference can be staged simultaneously; they
occupy separate named segments.

### Optional: stage a denser SA table for faster resolves

`shm -u INT` stages a **denser** suffix-array sample table than the one on disk, so alignment
does fewer LF-walk steps per SA resolve — trading extra shared memory for speed, without
rebuilding the index. Use it in place of the plain `bwa-mem3 shm ref.fa` above. An index that is
already staged keeps the table it has, and `shm -u 2` on it fails, so drop it first; `shm -d` drops
**every** staged index, so stage any other one (such as the `--meth` one) again afterwards:

```bash
bwa-mem3 shm -d                         # only if ref.fa is already staged
bwa-mem3 shm -u 2 --threads 16 ref.fa   # stage a stride-4 table from a stock stride-8 index
```

The synthesised table is byte-identical to one built at that rate, so alignments are unchanged.
To make the denser rate **permanent on disk** (picked up by every later `mem` and `shm` with no
flag), resample the index once with [`re-sa`](../cli/re-sa.md) instead. See
[CLI Reference — shm](../cli/shm.md#-u-int--densify-the-staged-sa-sample-table) for details.

## Align using the staged index

No extra flag is needed. When `bwa-mem3 mem` starts, it checks whether a matching shared-memory
segment exists. If one does, it attaches automatically:

```bash
bwa-mem3 mem -t 16 ref.fa R1.fq.gz R2.fq.gz > out.sam
```

## Inspect and drop staged segments

List all currently staged indices:

```bash
bwa-mem3 shm -l
```

Drop all staged segments:

```bash
bwa-mem3 shm -d
```

## When to use shared-memory indexing

Shared-memory indexing is most beneficial when:

- Aligning tens to hundreds of small samples (e.g. amplicon panels, targeted sequencing) where
  per-sample read time dominates the per-sample alignment time.
- Running a batch pipeline on a single large machine where the index fits comfortably in RAM
  (approximately 9.9 GiB for hg38 with the standard index, about 10.2 GiB staged with its
  seed jump table).
- The same reference is used for all samples in the batch; a new `shm` invocation is required
  for each distinct reference.

It provides little benefit when:

- Aligning a small number of large samples (WGS), where alignment time far exceeds index
  load time.
- The available RAM is insufficient to hold the index alongside the operating system and
  alignment worker processes.
- `/dev/shm` is mounted with the default `huge=never`, which puts the segment on 4 KB pages:
  alignment then uses about 26–33 % more CPU than with an index loaded from disk (hg38, 5M read
  pairs, `mem -t 16`, clang 19: +33 % on AMD Zen 4 (m7a.4xlarge) with AVX-512BW, +26 % on
  Graviton4 (m8g.4xlarge) with NEON). Mount it `huge=advise` or `huge=within_size` and re-stage; see
  [`shm` → Huge pages](../cli/shm.md#huge-pages-mount-devshm-with-hugeadvise-or-hugewithin_size).
  On Intel x86 and arm64 Linux hosts with a reserved 1 GB page pool, `shm --huge-pages` stages the
  index on 1 GB pages instead; see
  [`shm` → `--huge-pages`](../cli/shm.md#--huge-pages--stage-the-index-on-1-gb-huge-pages-linux-opt-in).

> **Warning — Drop and restage when you re-index**
>
> Segments are named by the basename of the index prefix. Before attaching one, `mem` compares
> its content (contig names, offsets and lengths, ambiguous-base runs and ALT flags, the
> reference length and base counts, and a sample of the suffix array) with the index files on
> disk. If you rebuild the index from another reference (e.g. after a reference update), or align
> against another directory's index of the same file name built from another reference, and the
> comparison sees the difference (it nearly always does; see below), `mem` prints a
> `[W::bwa_shm_attach] ... Not attaching it` warning and loads the index from disk: that run
> aligns to the files on disk, but each such run loads its own private copy, using more memory
> and starting slower. An identical copy of the index in another directory attaches. Restaging that
> prefix without dropping fails, when the comparison sees the difference, with
> `[E::bwa_shm_stage] ... does not match the index files at that prefix`.
>
> The comparison is a safety net, not a guarantee: it samples the index and does not read the
> reference sequence, so a rebuild that changes only a base or two can, rarely, go unnoticed, and
> a prefix with no index files on disk attaches whatever segment has its basename (see
> [`shm`](../cli/shm.md#staged-index-checked-against-the-disk)). A stale segment that is attached
> aligns reads to the old reference with no warning.
>
> Always drop the segment before re-indexing, then restage, so runs share the new index:
>
> ```bash
> bwa-mem3 shm -d &&
>   bwa-mem3 index --force ref.fa &&
>   bwa-mem3 shm ref.fa
> ```
>
> `shm -d` exits non-zero when it cannot remove a staged index (for example one staged with
> `--huge-pages` in another IPC namespace), and that index stays staged; the `&&` keeps the rebuild
> from running behind it.

---

**See also:**
[CLI Reference — shm](../cli/shm.md) ·
[Running in low memory](../low-memory.md) ·
[Best Practices — Multi-sample workflows](../best-practices/multi-sample.md) ·
[Best Practices — Anti-patterns](../best-practices/anti-patterns.md) ·
[User Guide — Threading and resource use](../user-guide/threading.md)
