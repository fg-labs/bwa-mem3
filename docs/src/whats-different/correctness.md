# Correctness Fixes

This page documents bugs present in upstream bwa-mem2 that bwa-mem3 fixes. Each
fix is isolated to a single PR so it can be reviewed independently and dropped
from `main` once upstream merges the equivalent patch.

## `@PG CL:` tab escaping (PR #54)

When a read-group string is passed via `-R '@RG\tID:x\tSM:y'`, the tab
characters in the argument were copied verbatim into the `@PG CL:` SAM header
field. The SAM specification uses tabs as field delimiters, so the resulting
header line appeared to have extra `ID:` and other tag fields embedded inside
`CL:`. Lenient parsers (samtools, htsjdk) tolerated the output; strict parsers
(noodles, some fgbio configurations) rejected the file as malformed.

The fix replaces each tab character with a space when building the `@PG CL:`
value in `src/main.cpp`. The `@RG` line itself is not modified, so the
read-group metadata is preserved correctly. A regression shell test
(`test/pg_cl_escape_test.sh`) asserts that the `@PG` line contains exactly
five tab-separated fields after the fix. Upstream issue reference:
[bwa-mem2#293](https://github.com/bwa-mem2/bwa-mem2/issues/293).

## SMEM buffer overflow on reads longer than 151 bp (PR #55)

bwa-mem2 hardcoded `READ_LEN 151` in `src/macro.h` to size the per-thread
`matchArray` SMEM buffer at compile time. The FMI walk wrote past this buffer
without bounds checking when reads exceeded 151 bp, causing memory corruption
that manifested as segfaults or silent wrong output on 300 bp MiSeq reads,
error-corrected long reads, and any run with a non-default `-k` that extended
seed length.

A second cap, `MAX_READ_LEN_FOR_LOCKSTEP 512`, guarded the lockstep driver's
per-slot stack arrays with a hard assert that aborted on anything longer.

The fix eliminates both compile-time caps. Every per-thread SMEM buffer is now
heap-allocated on the memory management context (`mmc`) and grown on demand
from each batch's observed `max_readlength`. The pre-walk grow in
`mem_collect_smem` sizes `matchArray[tid]` to `BATCH_MUL * BATCH_SIZE *
max_readlength`, and all array writes are bounds-checked with a structured
`smem_overflow_die` on overflow. Regression tests cover 300 bp, 1 kbp, and
3 kbp phiX reads; all three segfaulted before the fix and produce correct
NM:i:0 alignments after. Upstream references:
[bwa-mem2#210](https://github.com/bwa-mem2/bwa-mem2/issues/210) (issue),
[bwa-mem2#238](https://github.com/bwa-mem2/bwa-mem2/pull/238)
(closed unmerged upstream PR).

## `kswv` nrow==0 guard (PR #51)

When a SIMD batch contained only padding pairs (all `len1 == 0`), the DP loop
never executed and `nrow` was zero. The post-loop `rowMax + (i-1) * SIMD_WIDTH`
store still executed, walking SIMD_WIDTH bytes before the beginning of the
`rowMax` allocation. On glibc this produced a `free(): invalid pointer` abort;
on macOS libc it silently corrupted the heap.

The fix wraps the post-loop store in an `if (i > 0)` guard on all five SIMD
kswv kernels: NEON u8, NEON 16, AVX2 u8, AVX-512BW u8, and AVX-512BW 16. The
upstream patch [bwa-mem2#289](https://github.com/bwa-mem2/bwa-mem2/pull/289)
covered only the two AVX-512BW kernels; bwa-mem3 broadens it to the three
additional kernels carried in this fork. A dedicated regression test
(`test/kswv_nrow_zero_test.cpp`) builds all-padding batches and verifies each
kernel is clean under AddressSanitizer.

## kswv score2 plateau series (PRs #26, #27, #28, #29, #30, #31)

The batched mate-rescue Smith-Waterman path (`kswv`) contains a family of
related bugs across its SIMD kernels that inflated the suboptimal score
(`score2` / `XS`) and consequently deflated MAPQ relative to upstream
bwa-mem2.

**AVX-512BW dispatch guard (PR #26).** GCC with `-mavx512bw` automatically
defines `__AVX2__`, so the `#elif __AVX2__` branch in `src/kswv.h` and
`src/kswv.cpp` matched first on every AVX-512BW build. The 256-bit AVX2 kernel
produced only 32-lane results into 64-lane `score[]`/`te1[]`/`qe[]` arrays
sized for AVX-512BW; the upper 32 lanes held uninitialized values.
`mem_matesw_batch_post` read those bogus `te` values, `bwa_gen_cigar2`
returned NULL, and `mem_reg2aln` triggered an `a.cigar != NULL` assertion on
every AVX-512BW dispatch host (AWS c7a, c7i). The fix qualifies the `#elif
__AVX2__` guard with `!__AVX512BW__`, matching the existing pattern in
`bandedSWA.h`. Closes [issue #25](https://github.com/fg-labs/bwa-mem3/issues/25).

**AVX2 score2 plateau fix (PR #27 closed, PR #28 merged).** The AVX2 256-bit
`kswv` kernel added in PR #20 used a dense SIMD max over every `rowMax` row to
compute the suboptimal score. Scalar `ksw_u8` instead collapses consecutive
rows above `minsc` into a single `b[]` entry anchored at the max-score row,
then finds the best anchor outside the primary region. The dense max pulled in
tail rows from a plateau whose anchor sat inside the primary region, inflating
`XS` by 1–4 on a minority of reads and reducing MAPQ by 2–18 on those reads.
PR #27 (closed) temporarily disabled the AVX2 batched path. PR #28 fixes the
kernel itself by replacing the dense scan with a per-lane scalar emulation of
the `b[]` build-and-scan logic.

**NEON and AVX-512BW 8-bit port (PR #29).** The same dense-rowMax score2 scan
existed in `kswv_neon_u8` and `kswv_512_u8`. Confirmed on ARM: rebuilding
smoke-1M on darwin/arm64 pre-fix produced the identical four MAPQ regressions
as the AVX2 case. PR #29 ports the per-lane scalar `b[]`-emulation fix to both
kernels.

**AVX-512BW 16-bit port (PR #30).** `kswv_512_16` carried four bugs: the same
dense-rowMax plateau pattern, aggregate `maxl`/`minh` bounds instead of
per-lane bounds (a gap from PR #21), no `minsc` filter, and no `qe` mask. The
per-lane scalar emulation from PR #29 fixes all four naturally.

**NEON 16-bit rewrite (PR #31).** `kswv_neon_16` was effectively dead code
before this PR. Five interacting bugs produced 20,435 BAM diffs vs scalar
reference on smoke-1M `-A 2`: the score table reinterpreted `int16` xor
indices as `int8` lookups (inflating match scores by ~256 per cell), the table
was too small for the 16-bit SoA encoding, `rowMax` was never written, the
early-exit fired on row 0 for all pairs without a `KSW_XSTOP` target, and all
the fix-3 class bugs from PRs #28–#30 were missing. The PR rewrites the kernel
from scratch against `kswv_neon_u8`'s structure using 32-byte `int8` tables
indexed via `vqtbl2_s8`, per-lane freeze, `exit0` bitmap, and per-lane scalar
score2.

## `kseq2bseq1` zero-initialization (PR #22)

`bseq_read_orig` grows its sequence buffer with `realloc`, leaving tail entries
uninitialized. `kseq2bseq1` populated only `name`, `comment`, `seq`, `qual`,
and `l_seq` for each entry, leaving `sam`, `bams`, `n_bams`, and `cap_bams` at
whatever values `realloc` happened to return. PR #13 added an unconditional
`free(ret->seqs[i].bams)` in the output loop (`fastmap.cpp:571`), which turned
those garbage values into a crash — a `pointer being freed was not allocated`
abort under system malloc and a SIGSEGV under mimalloc — once input exceeded
the initial 256-sequence allocation. The crash was deterministic and
reproducible with `-t1`.

The fix is a single `memset(s, 0, sizeof(*s))` at the top of `kseq2bseq1`.

## `--legacy-reader` cut a read at its first NUL byte (PR #1019)

`kseq2bseq1`, the record copy of `--legacy-reader`, set a read's length with `strlen(s->seq)`, so a
read was cut at its first NUL byte with no message and exit 0: a 100 bp read with the bytes 0x00 0x01
at bases 51-52 aligned as `50M`, where the default reader gives `100M`. It now uses the parsed
length, `ks->seq.l`, as the default reader does, and as bwa 0.7.19 does (its `kseq2bseq1` sets
`s->l_seq = ks->seq.l`). bwa-mem2 v2.2.1 keeps the `strlen`, so it still cuts the read; see
[Equivalence](equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture). A read
longer than `INT_MAX` bases, which the `int` length cannot hold, now stops the run with an error, as
on the default reader. [#526](https://github.com/fg-labs/bwa-mem3/pull/526) fixed the same cut in `--meth`'s copy of a
read's original bases, which used `strdup`.

Input with no NUL byte in a read's sequence is byte-identical by construction: there
`strlen(s->seq)` equals `ks->seq.l`, and the default reader does not call `kseq2bseq1`. Input with
one changes only under `--legacy-reader`, and there it now gives the default reader's output. The
read itself is aligned whole; in paired-end input its mate's record changes with it (`MC`, `TLEN`,
and the pairing's MAPQ and flags). Other reads can change too: the legacy reader ends a batch once
the summed read lengths reach the batch size, so a longer read can move later batch boundaries,
and in paired-end input a pair that now aligns differently can shift the per-batch insert-size
estimate (not with `-I`, which fixes it). Both `--compat` targets keep the read whole too. Pinned
by the NUL-byte leg of `test/regression/mem_io_cli.sh`, which checks the default reader's record
field by field and requires the `--legacy-reader` SAM to equal it.

## Proper-pair flag from emitted alignment (PR #17)

In the `no_pairing` emission path of `mem_sam_pe` and `mem_sam_pe_batch_post`,
the proper-pair bit (`0x2`) was computed from `a[i].a[0].rb` regardless of
which alignment was actually emitted. When the primary's alignment score fell
below the reporting threshold `opt->T` but a non-primary ALT hit cleared it,
`mem_reg2aln` emitted `a[i].a[n_pri[i]]` while `mem_infer_dir` still read the
below-threshold primary. In that case the SAM flag did not reflect the
coordinates in the record.

`#17` stored the selected alignment index per mate in a `which[2]` array and
passed `a[i].a[which[i]].rb` to `mem_infer_dir`, so the proper-pair flag matched
the emitted record. **That derivation is now opt-in**: since
[#362](https://github.com/fg-labs/bwa-mem3/issues/362) the default reads `a[0]`,
as bwa and bwa-mem2 do, and `a[which]` is selected only under
`--proper-pair-from-emitted` — see the note below for why. The `a[0]` derivation
was present in the bwa-mem2 initial commit from 2019, inherited from bwa, which
still has it at 0.7.19 (`bwamem_pair.c:411`). Upstream reference: pre-existing,
no open upstream PR.

> **Opt-in since [#362](https://github.com/fg-labs/bwa-mem3/issues/362) — the
> default now matches both upstreams.** `0x2` is aligner-defined ("properly
> aligned according to the aligner"), so deriving it from `a[which]` is a
> defensible choice rather than a correction — and as a *default* it made
> bwa-mem3's output differ from bwa **and** bwa-mem2 simultaneously. The
> difference is confined to ALT-aware runs, and within those to the records
> where the emitted alignment is not the top-scoring one (`a[which] != a[0]`,
> which needs the read's top primary region to score below `-T` while its top
> ALT region clears it); a run without a `.alt` sidecar is byte-identical
> either way, excluding the `@PG` record, which records the command line.
> Measured at **3,013 of 10,134,006 records** on a 5 M-pair WGS
> slice (HG00096, GRCh38 with the standard `.alt`), on an AWS c6a.4xlarge host
> (AMD EPYC Milan, x86_64, AVX2 tier), all on decoy and ALT/HLA contigs, none
> on the primary assembly.
>
> The behavior is now reached via `--proper-pair-from-emitted` (a hard error
> with `--compat`, overridable via `--compat-allow-divergent`), and the default derives `0x2` from `a[0]` as bwa and
> bwa-mem2 do. This follows the same call [#256](https://github.com/fg-labs/bwa-mem3/pull/256)
> made on gap-open convention: where a fork-carried improvement moves output,
> the drop-in path takes upstream's answer and the improvement becomes opt-in.
>
> The divergence is unreachable without a `.alt` sidecar — `a[which] != a[0]`
> requires `n_pri < a.n`, i.e. the read has ALT hits, and `is_alt` is never set
> without one.

## 8-bit banded-SW envelope cap at `w = 124` (PR #422)

`bsw8_envelope_ok` — the gate that routes a seed-extension pair to the 8-bit
banded-SW kernel — admitted band widths up to `BSW8_MAX_W = 127`. The 8-bit kernel
encodes its band/position quantities as **signed-int8 diagonal offsets** spanning
`[-(w+1), w+3]` (the band-grow term `myband+1` and the tail-trim term `index+2`,
which reaches `w+3`). At `w >= 125` the positive edge `w+3` exceeds `+127` and wraps
negative: the band collapses on row 0, `head > tail`, and lanes die mid-alignment —
the pair then silently returns "no extension" (`score = h0`, `tle = qle = 0`,
`gscore = -1`) where the scalar and 16-bit kernels return the real extension. The
fix drops `BSW8_MAX_W` to **124**, so `w` in {125, 126, 127} route to the 16-bit
tier (exact, byte-identical to scalar) instead.

The overflow begins at `w >= 125`; `-w 127` is the characterized case — the one
user-supplied width that reaches the wrap on essentially every 8-bit-routed
extension (the wide-band retry doubling to 200/400 is already diverted to 16-bit).
`w = 125/126` also cross the boundary but corrupt only exotic pair shapes, so `-w 127`
is the width the tests reproduce. The default `opt->w = 100` never reaches the 8-bit
cap, so the drop-in path is **byte-identical** — verified by a records-only
(header-excluded) whole-aligner md5 on a 2×150 bp WGS workload, where `-w 100` output
is identical to `main`. A `getScores8` characterization test
(`test/unit/test_bandedswa_longread.cpp`, all six result fields vs the scalar
`scalarBandedSWA` oracle across the SIMD tiers exercised in CI; since the 8-bit exact
lane stop's clip-bound rule, `gscore` / `gtle` are compared only where the callers read
them) is byte-identical at
the `w = 124` bound and diverges at `w = 127`, locking the reason for the cap; at
`-w 127` this branch's records-only md5 matches an all-16-bit reference while `main`'s
8-bit tier differs.

## Vector banded-SW z-drop gate at `-d 0` (PR #424)

`scalarBandedSWA` gates its z-drop early-exit on `zdrop > 0`, so with z-drop
disabled (`-d 0`) it never truncates. The vector banded-SW kernels (8-bit and
16-bit, every SIMD tier) applied the z-drop test **unconditionally**: at
`zdrop == 0` they compared the running drop against a zero threshold and killed a
lane as soon as its score fell one point below the row max, truncating alignments
the scalar reference runs to completion. The two then disagreed on the query-end
fields (`gscore`/`gtle`), and once the vector stopped early, on the local fields
(`score`/`tle`/`qle`/`max_off`) too. The fix gates all six vector z-drop mask
updates (the three `ZSCORE16` macros and the three 8-bit wide-`epi32` paths) on
`zdrop > 0`, matching the scalar.

The effect is confined to **`-d 0` (z-drop disabled)**, where essentially all
extension pairs previously diverged between the vector tiers and the scalar
reference; disabled z-drop now preserves the alignments the old kernels wrongly
truncated. On the default `-d 100` the guarded branch is always taken, so the
kernels are **byte-identical** there and the drop-in path is unchanged. This was
verified by a controlled records-only (header-excluded) whole-aligner md5 A/B —
control (`main`) versus this branch on identical inputs, default flags, and
batching (`-K` held fixed for both runs) — on a 2×150 bp WGS workload (HG002,
hg38): the default-`-d 100` output matches the pre-fix baseline on both the ARM64
(NEON) and x86_64 (AVX2) tiers. At `-d 0` the fixed kernels' records-only md5
instead equals that same default-flags output — disabling z-drop preserves
exactly the alignments the default z-drop leaves untruncated on these reads —
while the old kernels diverge. A standalone kernel byte-identity gate also passes
at default parameters (extend and rescue). A regression test
(`test/unit/test_bandedswa_zdrop_gate.cpp`) compares `getScores8`/`getScores16` at
`zdrop == 0` to `scalarBandedSWA` on NEON, AVX2, and AVX-512BW: it fails on the old
kernels and passes on the fixed ones.

## 16-bit banded-SW per-lane band clamp (PR #423)

The three 16-bit banded-SW wrappers (`smithWatermanBatchWrapper16`, at 128/256/512
bits) computed the per-lane band-clamp reach with a **16-bit modular add**, reading
the sum back through a `uint16_t`. Because `qlen[l]` already holds `qlen * max_sc`,
the reach `qlen*max_sc + (end_bonus - o)` can go negative (a short query under a
large gap-open, e.g. `-O16`) or exceed 65535; the 16-bit add then wraps and the
clamp evaluates to a huge band that effectively disappears, so `getScores16` runs
the full band `w` where the scalar reference (`scalarBandedSWA`) clamps it as narrow
as 1. The 8-bit wrappers were already fixed for this; this ports the identical wide
`int` computation (mirroring the scalar "adjust `w` if it is too large" block) to
the three 16-bit wrappers.

The effect is scoped to **non-default scoring** (`-B9 -O16 -E3` and similar) on
short-query pairs, where the mis-sized band diverged from the scalar reference on
the query-end fields (`gscore`/`gtle`) and could change `score`, endpoints, and the
emitted alignment records. On bwa's default `-O6 -E1` at normal read lengths the
intermediate provably never wraps, so the wide-int path computes the identical
band and the drop-in path is **byte-identical by construction** — an
integer-arithmetic invariant that holds independent of host, compiler, and thread
count, so the proof (not any single benchmark) is the load-bearing evidence. A
controlled records-only (header-excluded) whole-aligner md5 A/B corroborates it:
control (`main`) versus this branch on a 2×150 bp WGS workload (HG002, hg38) at
default flags, with inputs, flags, thread count (`-t`), and batching (`-K`) all
held fixed across the two runs — so the batch composition is identical — on both
the ARM64 (NEON) and x86_64 (AVX2 and AVX-512BW) tiers. A `getScores16` band-clamp
regression test compares `score`, `tle`, `qle`, and `max_off` to the
`scalarBandedSWA` oracle unconditionally, and `gscore`/`gtle`
only when either side reports `gscore > 0` (a to-end alignment is observable),
across the wrap scoring sets on NEON, AVX2, and AVX-512BW: it fails on the old
kernel and passes on the fixed one.

## Symmetric ref/query length bounds guards on the SW wrappers (PR #467)

Every SIMD banded-SW wrapper (`getScores8`/`getScores16`, all widths) copies each
pair's reference window (`len1`) and query (`len2`) into the SoA lane buffers and
sizes the per-lane band from those lengths. `SeqPair::len1`/`len2` are signed
`int32_t`, and the wrappers previously did almost no length validation: five of the
six checked neither length, and the sixth (the AVX2 8-bit wrapper) checked only
`len2`'s **upper** bound — a non-fatal `stderr` warning plus a debug `assert` — while
no wrapper ever checked `len1` or a lower bound. So a **negative** length, an
out-of-range `len1` in any wrapper, or an over-limit `len2` in any of the other five
would index the SoA copy/padding buffers out of bounds (negative `k`) or wrap the
per-lane `uint8_t`/`uint16_t` band quantity. The guards are now symmetric: each wrapper
rejects both `len1` and `len2` outside `[0, MAX_SEQ_LEN8)` / `[0, MAX_SEQ_LEN16)`
via `err_fatal` **before any use of those lengths** — the SoA copy and padding
loops and the per-lane band-size calculation (`qlen[j] = len2 * max`, whose signed
multiply an unvalidated length could overflow) — and the fatal diagnostic states
the accepted range rather than only "exceeds".

This is an **invalid-input contract**, not a change to any aligned result: valid
alignment pairs always carry `0 <= len < MAX_SEQ_LEN`, so the guard is never taken
on the valid path and the emitted records are **byte-identical by construction** —
the change only converts previously-undefined behavior on malformed input into a
deterministic fatal error. Empirically, a record-level comparison of all result
fields against the pre-change baseline showed zero discordant pairs for the
extension and mate-rescue kernels on arm64 (Apple Silicon, NEON tier), over
synthetic pairs at query/reference lengths 100/150/250 (including ambiguous bases)
at a fixed batch composition; the x86 tiers (SSE4.1, AVX2, AVX-512BW) are built and
exercised on every CI run. That scopes the measured result to this workload, host,
and tier — the by-construction invariant above is what extends it to all valid
inputs.

---

## Banded-SW `qlen` band-clamp reach slot overflow (PR #468)

The batch banded-SW wrappers (`smithWatermanBatchWrapper{8,16}`, all widths)
pre-scale the per-lane band-clamp reach as `len2 * max_sc` and stash it in an SoA
slot the clamp loop reads back. That slot was the narrow per-lane element type —
`uint8_t` on the 8-bit tiers, `uint16_t` on the 16-bit tiers — so the scaled reach
wraps once `len2 * max_sc` exceeds 255 / 65535. `max_sc` is the largest
scoring-matrix entry, i.e. the match reward `A` (mismatch and ambiguous entries are
stored negative), so the wrap trigger is `len2 * A` crossing the slot ceiling and
does **not** depend on `-B`. A wrapped reach makes the vector band **narrower** than
`scalarBandedSWA` computes (which keeps the reach in native `int`), so the extension
can miss an off-diagonal optimum the scalar reference finds. The fix carries the
scaled reach in a wide `int32_t qlen_scaled[]` slot, matching the scalar band
formula exactly. This is the storage-slot sibling of #423, which fixed the reach
*sum* (a `uint16_t` modular add) but still read `len2 * max_sc` back from the narrow
slot.

The reachable divergence is the **16-bit tier only**. On the 8-bit tier the
production routing envelope (`bsw8_envelope_ok`) admits a pair only when
`h0 + len2 * A < 255 - max_step` with `len1 >= len2`, so `len2 * A < 255` for every
routed pair and the narrow `uint8_t` slot never overflows — the 8-bit widening is
**defensive** (no shipped-output change). The 16-bit slot overflows at
non-default `-A >= 3` with a long query segment (`len2 * A > 65535` — e.g.
`len2 ~ 21846 bp` at `-A3`; `MAX_SEQ_LEN16 = 32768` caps `len2 <= 32767`). Output can
diverge only when an off-diagonal optimum requires a band wider than the wrapped
reach; `-A2` cannot reach it (`len2 * 2 <= 65534`). On bwa's default
`-A1` and normal read lengths the product never wraps, so the wide slot computes the
identical band and the emitted **alignment records** are **byte-identical by
construction** for a fixed batch composition — an integer-arithmetic invariant
independent of host, compiler, and thread count; the SAM header block is outside this
claim.

A `getScores{8,16}` band-clamp regression test compares `score`, `tle`, `qle`, and
`max_off` — plus `gscore`/`gtle` under the kernel's query-end contract — to the
`scalarBandedSWA` oracle across the wrap scoring sets, including a case that
constructs the reachable 16-bit long-read overflow: it fails on the old narrow-slot
kernel and passes on the fixed one (18 subcases across 3 doctest cases, 36 assertions).
Its pairs are generated with deterministic, bounded query/reference lengths at a fixed
batch composition, and it runs on the SIMD tier its binary is compiled for — SSE4.1 and
AVX2 on CI's x86 rows, and NEON on the arm64 row and local Apple Silicon builds.
A full-field kernel byte-identity gate over the extension and mate-rescue result
fields — every field
per pair, 60,009 pairs per cell — additionally showed **zero** discordant pairs at
query/reference lengths 100/150/250 for default `-A1` (and a 10%-ambiguous-base
variant) and non-default `-A3` on the forced 16-bit tier, at a fixed batch
composition on arm64 (Apple Silicon M2 Max, NEON tier); the x86 tiers (SSE4.1, AVX2, AVX-512BW) are built and exercised
on every CI run. That scopes the measured result to this workload, host, and tier —
the by-construction invariant above is what extends it to all valid inputs.
bwa-mem2 inherits the same narrow-slot overflow, so on the affected reads this
diverges from bwa-mem2 while converging bwa-mem3's vector tiers onto its own scalar
reference.

---

## `--meth` SEQ restore clamps unsupported bytes to `N` (PR #463)

In `--meth` mode the original read sequence is restored into the emitted BAM `SEQ`
field. When PR #463 landed this took one of four branches, chosen by whether the
pre-c2t original sequence (`meth_orig_seq`, else a `YS:Z` comment carrier, since
removed; a `YS:Z` in a FASTQ comment is now filtered) was available and by the
read's orientation:

- **Forward, original sequence available** (until PR #994) — the bytes were copied
  directly from the original sequence (only lowercase folded to uppercase); they did
  **not** pass through `nst_nt4_table`, so a `-` reached the record builder as `-`, and
  `bam_set1`'s 4-bit packing stored it, like any byte outside the IUPAC codes, as `N`.
- **Reverse, original sequence available**, plus both **fallback paths** (original
  sequence missing, restoring from `s->seq`, forward and reverse) — each ASCII base is
  mapped through `nst_nt4_table` and used to index a five-character string literal
  (`"ACGTN"` / `"TGCAN"`, indices 0–4).

When PR #463 landed, `nst_nt4_table` mapped `A/C/G/T/N` (and their lowercase forms) to
`0..4` and every unrecognized byte to `4` — with one exception: `-` mapped to `5`. Index
`5` selected the literal's terminating NUL, so on the three lookup-based paths a `-`
emitted a `'\0'` into `SEQ`: an in-bounds read of the string terminator, but corrupt
output rather than an out-of-bounds access. PR #463 clamps any index `>= 4` to `4`, so on
those paths a `-` emitted `N`.

This is scoped to **`--meth` mode only**. On the lookup-based paths the clamp changed
output **only for a `-` byte** — then the single input that mapped to `5` — which rendered
as `N` instead of a corrupt NUL; every other byte already resolved to an index in `0..4`,
so its output was unchanged. That equivalence is **by construction** — the clamp alters
the result solely for the `bi == 5` case — not a measured-fixture generalization. The
direct-copy forward path of that time (whose `-` was already packed as `N`) and the
default (non-`--meth`) output were unaffected.

Since PR #639, `nst_nt4_table` maps `-` to `4` (see [A read base `-` is scored as
`N`](#a-read-base---is-scored-as-n-pr-639)), so no byte reaches index `5` any more and the
clamp stays only as a guard. A `-` is `N` in `SEQ` on every path;
`test/regression/meth_nul_base.sh` checks it on a forward-strand read. Since PR #994 the
forward branch maps through `nst_nt4_table` too, and the four branches are two, one per
strand, over whichever source is present (see [`--meth` forward-strand `SEQ` kept IUPAC
letters](#--meth-forward-strand-seq-kept-iupac-letters-pr-994)).

## `--meth` forward-strand `SEQ` kept IUPAC letters (PR #994)

The forward direct-copy branch above folded lowercase to uppercase and passed every other byte to
`bam_set1`, whose 4-bit packing keeps the IUPAC codes. A read base `y` or `R` came out as `Y` or
`R` in a forward-strand `--meth` record, while the reverse-strand branch, the two fallback
branches and plain `mem` write `N` for any byte outside `ACGT`. The forward branch now maps each
base through `nst_nt4_table` into `"ACGTN"`, as the other three do; the
`meth_orig_seq` and `s->seq` branches, now the same apart from their source, are merged.

`--meth` only, SAM and `--bam` alike (both serialize the record this branch builds). The branch
runs for every record that writes `SEQ` with FLAG `0x10` clear: forward-strand primary and
supplementary records, and also unmapped records, whether the mate is unmapped too, the read is
single-end, or the mate is mapped forward (an unmapped read placed at a reverse-strand mate takes
the mate's `0x10` and the reverse branch, which already wrote `N`). Secondary records write `SEQ`
as `*`, except the split parts of a read that `--meth`'s implied `-M` writes with FLAG `0x100`
in place of `0x800`: those keep their hard-clipped `SEQ` and go through the same branches. In
those records the bytes that change are the IUPAC letters (`M R W S Y K V H D B`, either case), which were kept, plus `=` (kept as `=`) and the digits `0`-`3` (packed as
`A`/`C`/`G`/`T`), all now `N`. `A/C/G/T/N` in either case, `-`, `.` and every other byte were
already packed as `N` or their uppercase base, so reads without such bytes are byte-identical by
construction. As a spot check of that argument (a one-off run, not a CI test), on an Apple M1 Max
(arm64, NEON tier) 2,000 simulated 150 bp bisulfite pairs on phiX, run SE, PE, PE with 30%
lowercase bases, and PE with `--bam`, gave records identical to the parent commit's (`@PG`
aside). `XM`, which calls only `C`/`T` (`G`/`A` on the bottom strand) at a
reference cytosine, is built from the restored bases before packing and reads every such byte as
neither, so it and every other field are unchanged. Output without `--meth` does not use this
writer. `test/regression/meth_nul_base.sh` checks a forward read with `y`, `R`, `n` and `.`, a
reverse-strand read with `k` and `M` (both also with lowercase bases), an unmapped pair with
IUPAC letters in both reads plus `=` and `2` in one, an unmapped read placed at a forward mate
and one placed at a reverse mate, and a single-end split read whose FLAG `0x100` part writes
`SEQ`, with the paired records compared between SAM and `--bam`.

## A read base `-` is scored as `N` (PR #639)

`nst_nt4_table` (`src/bntseq.cpp`) maps a read's bases to 2-bit codes: `A/C/G/T` (either case)
to `0..3` and every other byte to `4`, the `N` code, except `-`, which bwa and bwa-mem2 map to
`5`. No scoring matrix has a row or column for `5`, so every alignment kernel scored a `-`
however its `N` test happened to work. At the default scoring, a `-` against a reference
`A/C/G/T` scored `w_ambig` (`-1`) in the 8-bit extension kernels and in the 16-bit SSE4.1 and
AVX-512BW kernels, but `w_mismatch` (`-4`) in the 16-bit AVX2 and NEON kernels, and the scalar
paths (`scalarBandedSWA`, `ksw_extend2`) built their query profile from `mat[k*5 + 5]`, reading
the next matrix row (`-B` against `A/C/G`, `-1` against `T`) and, against a reference `N`, one
byte past the matrix. So a record for a read with a `-` could depend on the SIMD tier and on
whether its extension took the 8-bit or 16-bit kernel: on 200k WGS pairs (HG00096, hg38) with
a few `-` bases in about 5% of reads, the AVX-512BW tier differed from AVX2 and NEON on 14
pairs, every one with a `-` in a mate (x86_64 on AMD Zen 4 at forced AVX2 and AVX-512BW,
arm64 on AWS Graviton 4 at NEON, clang 19.1.7). The CIGAR, `NM` and `MD` pass
(`mem_reg2aln`) already re-encoded `5` as `4`, and SEQ already printed `N` for it.

`-` now maps to `4`, so a read `-` is an `N` on every path: seeding, extension and mate rescue
at every tier and width, the scalar paths, `--meth`, the rescue filters, CIGAR/`NM`/`MD` and
SEQ. The reference parser treats every code `>= 4` as a hole keyed on the raw character, so
index construction is unchanged. Reads that contain a `-` change directly: their extension and
rescue scores now equal those of the same read with `N` in place of each `-`. No other table
entry moves, so every other read is encoded and scored as before; input with no `-` is
byte-identical by construction. In paired-end input with `-` reads, another pair in the same
batch can still change indirectly, because a `-` pair whose alignment moves can shift the
insert-size estimate (`mem_pestat`) that pairing, mate rescue and MAPQ use for the whole
batch, and that an auto `--extend-mate-concordant` window carries into the next batch's chain
cap (not with `-I` or `--insert-size-file`, which fix the estimate). This
holds under both `--compat` targets too: bwa and bwa-mem2 score a `-` by the out-of-row
matrix read above (and bwa-mem2's x86 8-bit mate rescue as query padding), and both print a NUL
byte in SEQ for it, so no record with a `-` was byte-identical to either upstream before this
change, and emulating them would mean a sixth query class in every kernel to reproduce output
that is not valid SAM.

Pinned by `test/regression/dash_read_as_n.sh` (a `-` fixture equals its `N` twin and is
identical across the host's tiers, at the default scoring, on the 16-bit kernels, at a scaled
scoring and under both `--compat` targets) and `test/nst_nt4_decode_test.cpp` (no table entry
above `4`, so the conversion is idempotent).

## Extension staging copied a chain's windows once per seed (PR #524)

Before banded extension, `stage_seed_extension` copies each seed's extension targets into
per-thread staging buffers: the reversed reference prefix and the reference suffix of the
chain's window, and the reversed read prefix and the read suffix. That per-seed staging is
inherited from bwa-mem2. Every seed got its own copy, and the reference window spans the whole
chain, so a chain cost O(seeds x chain span) bytes (O(seeds x read length) on the read side).

A 150 bp read from a long homopolymer or short tandem repeat has an SMEM with tens of thousands
of hits; seeding keeps a `max_occ` (500) sample of them, and when their spacing is within the
band they all chain into one ~500-seed chain spanning the repeat. A batch of a few hundred such
reads grew the reference staging buffer past its `int32` offset range, and `mem` aborted with
`seqBufRef in stage_seed_extension cannot grow past the int32 offset range`. `--meth` hit it
most readily (it disables the ungapped fast path), but the default path failed the same way.

Every left target of a chain is a suffix of one reversed prefix and every right target a
suffix of one forward suffix, so each is now staged once per chain and each extension points
into the shared copy. Each extension reads exactly the bytes it read before (only their offset
in the staging buffer changes), so on any input that did not abort the emitted records are
**byte-identical by construction**. Inputs that aborted because a many-seed repeat chain copied
its window once per seed, such as the homopolymer reads above, now complete. The `int32` staging
limit itself is unchanged, so a batch whose once-per-chain windows still exceed it (as
kilobase-scale reads can) still aborts with the same error.

Measured scope: SAM minus `@PG` compared against `main` and identical on an AWS c8g.8xlarge
(Graviton4, arm64, NEON kernel tier, Amazon Linux 2023, clang 19.1.7) for hg38 (GRCh38 with
ALT/decoy) with 200,000 real WGS pairs (HG00096) at `-t 32` and `-t 8`; 20,000 simulated pairs on
the 1 Mb synthetic reference, paired (`-t 1`/`-t 8`, `-P`, `-5SP`, `-a`, `-M`, `--bam=0`,
`-P -a`) and single-end; and `--meth` on 3,000 bisulfite-converted pairs, paired with `-C` and
single-end. An earlier revision (reference-side sharing only) was also identical on an Apple M2
Max (arm64, NEON, clang 21.1.8) for 200,000 HG002 WGS pairs on hg38 and 20,000 simulated phiX
pairs. x86 was not compared against `main` for this change; CI's cross-arch check (this branch
on x86-64, AVX-512BW where the runner has it and otherwise AVX2, and on arm64 NEON; ~415K
simulated chr17 pairs) found identical alignment records, and
the staging code is common to every SIMD tier, running before the tier-specific kernels. Pinned by
`test/regression/repeat_chain_extension_window.sh`.

## 8-bit banded-SW score for a negative seed score depended on its SIMD group (PR #528)

The 8-bit banded-SW extension kernels (`smithWaterman128_8`, `smithWaterman256_8`,
`smithWaterman512_8`, the last now the template `smithWaterman512_8Impl<SIGNED8>`, one
instantiation per score domain) keep each lane's best score in a wide per-lane side channel,
`best_abs`, seeded with the raw seed score `h0`, while the byte DP state is seeded with `h0`
clamped to 0. The per-row wide update ran `best_abs = max(best_abs, byte max)` over every
lane of the group whenever *any* lane's maximum advanced that row, on the assumption that
`best_abs` is never below the byte max. A negative `h0` breaks that assumption: a lane whose
cells never score above 0 was lifted from `h0` to 0 exactly when another lane in its group
advanced, and kept `h0` otherwise, so its `score` depended on which pairs shared its group.
The fix updates `best_abs` only on lanes whose maximum advanced that row, as `xrow` already
was, so a negative-`h0` lane now reports what the scalar kernel reports whatever it is
batched with. (On aarch64, Apple silicon included, `smithWaterman128_8` runs a lean per-row
path, `BSW8_ROW_LEAN` in `src/bandedSWA.cpp`, that does not keep `best_abs` per row, and so
does the 8-bit lane-compaction driver, `src/bandedSWA_compact.inc`. The
byte maximum only rises, and only on the rows where the masked update above fires, so the
path rebuilds the same value at the result store: `max(h0, final byte maximum)` for a lane
whose maximum ever advanced, and `h0` otherwise.)

Negative seed scores occur only under **`--meth`**, where a seed found in converted space is
rescored in original space. There, before the fix, the extension-DP dedup's state (`--dedup`,
default `auto`, which latches on or off from measured wall time) changed which pairs share a group, so identical
`--meth` runs could place a few MAPQ-0 multi-mapper pairs differently (`XA`/`HN` changing,
occasionally the pair moving to another contig). With the fix, `--meth` output no longer
depends on the dedup state, the thread count, or the SIMD tier (AVX2 matches AVX-512BW).
Versus the previous release, `--meth` records whose extension had a negative seed score can
change: on a 5 M-pair EM-seq panel sample, 707 of 10.37 M records under
`--meth-scoring neutral` and 950 under `genomic`; `--meth-scoring collapsed` output was
unchanged on that sample. For `h0 >= 0` the masked update is the identity, so **non-`--meth`
output is byte-identical by construction**, corroborated by identical md5s on 5 M-pair WGS
and WES slices with the dedup at `auto` and forced on. Pinned by
`test/bandedswa_negative_h0_test.cpp`, which compares every result field against the scalar
oracle and against the pair scored alone (`gscore` / `gtle` only where the callers read them,
since the 8-bit exact lane stop's clip-bound rule).

## Extension retry ladder stopped early on the ungapped band bound (PR #540)

Before banded SW, the ungapped fast path can prove a *tight band* for an extension: no
alignment reaching a diagonal offset at or beyond it can score above the ungapped walk. The
retry ladder (`w = 100`, then `200`, ...) stopped as soon as the band it had run covered that
bound. Otherwise it stops on the same per-rung test as bwa and bwa-mem2, which have no ungapped
fast path: the score is unchanged from the previous rung, or the alignment's maximum diagonal
offset stayed under three quarters of the band. (bwa-mem3's ladder then allowed up to four
rungs where upstream allows two; see the next entry.) The bound keeps the score right, but when
it stopped the ladder at `w = 100` where the full ladder goes on to `w = 200`, the region
recorded a band width of 100
instead of 200. That width bounds the contained-seed test that decides whether a later seed in
the same region is extended at all, so a seed that bwa skips was extended, and its region's
score could become `XS`. On a synthetic 306 bp read the primary alignment was unchanged
(`143M18I145M`, `AS:i:193`), but `XS` was 91 where bwa 0.7.19 reports 37, as does bwa-mem3
built with the ungapped fast path compiled out (a local build; no option selects it). The bound
also does not pin the kernel's early-termination control flow at the wider rung, so the recorded
extent fields were not provably the full ladder's either.

The ladders that claim byte-identity (the default certified adaptive band, and the full-width
ladder with it disabled, `--no-band-cert`) no longer stop on the bound. At every rung from
`w = 100` up they apply exactly the full-width stop test, so they are **byte-identical to the
full-width ladder by construction**. The certified narrow probe reads a separate probe band:
it equals the tight band on pairs that carry one, is also set for extensions of up to 512 bases
that the ungapped fast path cannot finalize, and is set as a marker when the band bound's
numerator is <= 0. It only decides whether a pair enters the probe and at which bucket width;
the probe still finalizes on its own certificate, which is unchanged. The non-byte-identical `--adaptive-band` ladder (also selected
by `--fast` unless `--no-adaptive-band`) keeps stopping on it on the tiers where it narrows the
starting band; on the 8-bit tier, which starts at `w = 100` and handles the short extensions
that carry a tight band, it now uses the exact ladder too, so `--adaptive-band` stays a no-op on
short reads. The removed early stop almost never fired on its own: on 2 x 1 M 150 bp WGS reads
it never stopped a pair that the ladder's own test would not have stopped, and on 1.86 M
~250 bp single-end SBX HG002 reads it did so for 12 of 24.5 M ladder accepts, none of which
changed a record. Because those pairs now run one more rung, the cost is negligible.

Measured scope: SAM minus `@PG` identical to `main` and to `main` with the ungapped fast path
compiled out, on an Apple M3 Ultra (arm64, NEON, Apple clang 21.0.0), hg38 (GRCh38 with
ALT/decoy), `-t 16`, for 1 M HG002 WGS pairs (paired, single-end, `-A 2 -B 8`, and
`-O 8 -E 2`), 5 M HG00096 WGS pairs, and the 1.86 M SBX reads. Wall time on the 5 M pairs was
32.07-32.12 s against 32.11-32.20 s for `main` (3 interleaved runs each), within run-to-run
noise. `--adaptive-band` output was identical to the default on the 1 M HG002 pairs and to
`main --adaptive-band` on the SBX reads (8.92-8.94 s against 8.95-9.05 s wall). Pinned by `test/tight_band_xs_test.sh`, which checks bwa 0.7.19's record for that read
by default, under `--compat=bwa-mem2`, `--no-band-cert`, and `--adaptive-band`.

---

## Extension retry ladder ran four rungs where upstream runs two (PR #543)

bwa and bwa-mem2 both define `MAX_BAND_TRY 2`: an extension is scored at the band width `-w`
(100), retried once at twice that if the stop test fails there (the score changed and the
alignment's maximum diagonal offset reached three quarters of the band), and the 200-wide
result is then kept whatever the test says. bwa-mem3 had carried `MAX_BAND_TRY 4` since #58,
where it served an initial-band experiment (start at 8 and double) that the same change
reverted, leaving the ladder at `[100, 200, 400, 800]`. A pair that failed the stop test at
200 therefore ran on. That is not a no-op: the wider rungs can find a different alignment when
a gap lies beyond diagonal offset 200, and they always record a wider band width on the
region, which bounds the contained-seed purge, the CIGAR band in `mem_reg2aln` and the band
in `mem_patch_reg`.

When it can happen is bounded exactly. Failing the test at 200 needs a record-setting cell at
diagonal offset 150 or more, which costs a gap of at least `o_min + e_min * 150` and pays back
at most `a` per aligned column, so the extension needs more than 156 query bases at the
default `-w` and scoring (`a*L > o_min + e_min*3w/2` in general). A 150 bp read at the default
`-w` never has such an extension; longer reads can. A synthetic 900 bp read with insertions at
diagonal offsets 80, 150 and 250 reports `209M80I141M70I125M275S`, `AS:i:248` in bwa 0.7.19 and
reported `209M80I141M70I130M100I170M`, `AS:i:267` under the four-rung ladder, in every
exact-ladder mode (default, `--compat=bwa-mem2`, `--no-band-cert`).

The exact ladders now have upstream's two rungs: the default certified ladder runs its narrow
probe and then `[100, 200]`, and the full-width ladder (`--no-band-cert`) runs `[100, 200]`.
`--adaptive-band`'s narrowing tiers keep their four rungs, since that ladder is not
byte-identical by design and needs them to climb from its narrow start; its 8-bit tier follows
the exact ladder, so it stays a no-op on short reads. The ladder is shared code, identical on
every SIMD tier.

Measured scope: on an Apple M3 Ultra (arm64, NEON, Apple clang 21.0.0), hg38 (GRCh38 with
ALT/decoy), `-t 16`, SAM minus `@PG` was identical to the previous ladder on 1 M HG002 WGS
150 bp pairs (paired and single-end), 1.86 M ~250 bp single-end SBX HG002 reads (also under
`--adaptive-band`), and the 1 M pairs at `-A 2 -B 8` and `-O 8 -E 2`: no extension there
reached a third rung. On 100 HG002 HiFi reads under `-x pacbio` the former ladder accepted
1,472 extensions at 400 and 153 at 800. The records of 4 reads changed (2 under
`--compat=bwa-mem`), and under `--compat=bwa-mem` all 109 records now match bwa 0.7.19 exactly
(4 lines differed before). Pinned by `test/ladder_rungs_test.sh`, which
checks bwa 0.7.19's record for the 900 bp read, its reverse complement (a left extension) and
a read shaped for `--adaptive-band`'s narrowing rungs, in the exact-ladder modes and, for the
last, under `--adaptive-band`. `test/unit/test_extension_ladder.cpp` checks the length bound on
a model of the ladder over a parameter grid against both `scalarBandedSWA` and upstream's
`ksw_extend2`, and that past it a third rung changes the committed alignment.

## Ungapped fast path: record tie-break and z-drop (PR #544)

Before banded SW, an extension whose diagonal holds at most `x_threshold` mismatches (one at
default scoring) is committed from an ungapped walk instead, since no gapped alignment can tie
it. The walk must then reproduce every field the extension kernel would have reported, and two
did not match:

- The walk moved its record to the *later* of two tied positions, while the kernels'
  cross-row record test is strict (`m > max`, the earlier row keeps a tie; the rightmost
  tie-break the comment cited is the kernels' within-row rule, which a diagonal walk never
  exercises). A diagonal that returns to its record without exceeding it, a mismatch followed
  by exactly `b/a` matches, therefore reported a longer `qle`. At the default `-L 5` the
  difference is invisible: such an extension ends at its record, so the query-end score equals
  the local score and the clip decision takes the query-end branch on both sides. It shows
  under `-L 0`, where bwa reports `5S145M` and bwa-mem3 reported `150M` with `NM:i:1`, and
  under gap costs that admit a second mismatch after the tie (`-O 20`: `7S143M` against
  `2S148M`).
- The kernels z-drop when the score falls more than `-d` below the running maximum, and one
  mismatch drops it by `b`. With `-d` below `b * x_threshold` the kernels stop at the mismatch
  where the walk went on: under `-d 3` bwa reports `11S139M`, `AS:i:139` and bwa-mem3 reported
  `150M`, `AS:i:145`.

The walk now records a new maximum only on a strict increase, and `ungapped_analyze` falls
back to the kernel when `b * mismatches` exceeds a positive `-d`. The fast path is also off
when `-w` is below 2 (0 or 1): at those widths the ladder cannot accept its first rung, so the
band it records would differ from the fast path's. That also drops the tight-band bound there.
The full argument that a HIT commits exactly the ladder's fields, including the case where the
diagonal falls to zero, is written above `ungapped_analyze` in `src/ungapped_ext.h`. It is
checked in `test/unit/test_ungapped_fastpath.cpp` against both `scalarBandedSWA` and upstream's
`ksw_extend2` over a `-A/-B/-O/-E/-L/-d/-w` grid (asymmetric gap costs and queries up to the
fast path's 512-base limit included) with random and adversarial pairs, and end to end in
`test/ungapped_hit_parity_test.sh`.

At default parameters the output is unchanged: the z-drop guard is inert at `-d 100`, the
`-w` gate cannot fire at `-w 100`, and the tie-break is invisible at `-L 5` with one admissible
mismatch. Measured scope: on an Apple M3 Ultra (arm64, NEON, Apple clang 21.0.0), hg38 (GRCh38
with ALT/decoy), `-t 16`, SAM minus `@PG` was identical to the previous build on 1 M HG002 WGS
150 bp pairs (paired and single-end), 1.86 M ~250 bp single-end SBX HG002 reads, and the 1 M
pairs at `-A 2 -B 8` and `-O 8 -E 2`. On the 1 M pairs, bwa-mem3 under `--compat=bwa-mem` now
matches bwa 0.7.19 line for line at `-L 0`, `-O 20` and `-d 3`, where 8,158, 485 and 210,601
reads changed (29,824, 1,588 and 836,494 lines differed from bwa before), as well as at
defaults. Wall time on 5 M HG00096 pairs was 31.90-32.05 s against 32.07-32.24 s before
(3 interleaved runs each).

A later change, [#851](https://github.com/fg-labs/bwa-mem3/pull/851), lets the walk also commit a diagonal with one mismatch
more than `x_threshold` (two at default scoring) when a certificate proves that no gapped path
ties it: with one gap run at most (the scoring guards rule out two), only the few shifted
diagonals a gap of cost at most `(x_threshold + 1) * (a + b)` reaches can compete, and each is
checked against the walk's record. Scorings outside its guards leave it off. The proof is
written above `UngappedX2` in `src/ungapped_ext.h`. `test/unit/test_ungapped_x2.cpp` checks
every certified pair against both kernels at the caller's band and two other widths:
exhaustively over a binary alphabet for queries of up to 7 bases at the default scoring and up
to 6 under five other scorings, with 0, 1, 2 or 4 target bases past the query; on randomized
pairs (queries up to 150 bases, longer target tails), scorings and band widths beyond that; and
on fixed shapes the certificate must decline (an insertion reaching the last column, a dying
diagonal, an ambiguous target base past the query end, a scoring only the stale seed-row guard
excludes). By design it changes no output field. Measured scope: SAM minus `@PG` was identical
to the parent build on an Apple M3 Ultra (arm64, NEON, Apple clang 21.0.0) on chr21 (200 k real
150 bp pairs and their first reads single-end; wgsim 250 bp and 100 bp, paired and single-end;
300 1.5-8 kb reads), E. coli and phiX pairs, and `--meth` chr21 and phiX pairs, in both index
layouts, at `-t 8` and `-t 1`, with `BWA3_EXT_STAGED=0`, `--keep-contained-ext` and
`--compat=bwa-mem2`, with `-a` on the chr21 pairs and long reads, and, on the chr21 pairs, the
100 bp pairs, the long reads and phiX, at `-B 2`, `-A 2 -B 5 -O 7 -E 2`, `-O 3,9 -E 1,3`,
`-w 3`, `-w 1`, `-d 15`, `-k 15` and `-c 2000`; and on the 5 M-pair HG00096 WGS slice (hg38,
`-t 16`, clang 19.1.7) on AWS Graviton 4 (NEON), AMD Zen 4 and Intel Sapphire Rapids (AVX2 and
AVX-512BW).

## `--meth` mate rescued off a reverse-strand anchor took the other strand (PR #553)

Mate rescue searches for the missing mate in a window next to its anchor. The window lies on one
strand half of the doubled reference: normally the anchor's, but `bns_clamp_window` picks the
half from the window's midpoint, so near the end of the last contig it can be the other one.
Under `--meth` the rescue scores the mate with the matrix that frees its read's conversion,
`(mate_meth_ot ^ is_rev) & 1`, where `is_rev` says only whether the mate lies on the opposite
strand *from the window's half*. That choice is relative to the window's half, and it is the
right matrix for that window. `mem_matesw_batch_post` stored the same value as the rescued
region's `meth_hypothesis`, which the rest of the aligner reads as the genome-strand hypothesis
(OT or OB) and flips itself for regions in the reverse half: chain extension, and `mem_reg2aln`
when it regenerates the CIGAR. The two agree only when the window is on the forward half.

So a mate rescued off a reverse-strand anchor came out with the other strand: an OT read 1
mapped forward was written `XG:Z:GA`, an OB read 2 mapped forward `XG:Z:CT`, and its `XM:Z` was
read off the wrong base. The same happened to a mate rescued off a forward anchor whose window
was clamped onto the reverse half at the end of the last contig. `mem_reg2aln` regenerated the
mate's CIGAR and `NM` under the other conversion, so each C→T (or G→A) counted in `NM` as a
mismatch (`MD`, literal under `--meth`, lists every difference either way and only follows the
CIGAR);
the global regeneration could also place an indel differently, which can move `POS` by a few
bases. The rescued span (`qb`/`qe`, and so any soft clip) and the rescue score were computed with
the right matrix, so the mate's locus, the pairing, `AS` and `XS` did not change, nor did `MAPQ`
except where `--chimera-qc` caps it on the regenerated CIGAR (below); the
anchor's record changes only where it describes the mate (`MC:Z`, and `PNEXT`/`TLEN` when `POS`
moved). A rescued region kept as an alternative hit carries the same hypothesis, so its CIGAR and
edit distance in `XA:Z` can change too. With the opt-in QC filters the flags can change as well:
`--set-as-failed f|r` tests the mate's strand, and `--chimera-qc` its longest match in the
regenerated CIGAR (also capping `MAPQ` at 1), and either result is propagated to every record of
the pair (`0x200` set, `0x2` cleared).

The fix takes the stored hypothesis from the rescued region's own strand, as the extension and
`mem_reg2aln` do: the mate's read-number chemistry XOR whether the region lies in the reverse half.

This is scoped to **`--meth` paired-end mate rescue** (every chemistry and `--meth-scoring` mode,
TAPS included) **whose window lies on the reverse half**. Other records are byte-identical by
construction, apart from a rescued alternative hit in `XA:Z`: the stored value is unchanged
whenever the window is on the forward half, and the hypothesis is `-1` off `--meth`, so mates
placed from their own seeds, single-end runs, `-S` runs and the default (non-`--meth`) path are
unaffected. Pinned by `test/regression/meth_rescue_strand.sh`, which builds one rescued mate per
fragment strand and anchor strand plus one at the end of the contig whose window is clamped onto
the reverse half. Under collapsed and genomic scoring each must keep its position, strand and
`XG`, align full length with `NM` equal to its planted errors, and have exactly its converted
cytosines called in `XM`; under `--meth=taps` its strand and `XG`, with no conversion in `NM`.
The reverse-anchor and contig-end mates fail it without the fix.

## Banded-SW extension results depended on their SIMD lane group (PR #565)

The banded extension kernels (`smithWaterman128_8`/`_16`, `smithWaterman256_8`/`_16`,
`smithWaterman512_8`/`_16` in `src/bandedSWA.cpp`) score a group of pairs at once, one per
SIMD lane, over one column range per row: the union of the lanes' bands. Each lane is masked to
its own band `[head, tail]`. The reference is bwa's scalar `ksw_extend2` (bwa-mem3's
`scalarBandedSWA`), which at row `i` computes columns `[beg, end)`, stores `eh[end] = {H, 0}`
and leaves every cell right of `end` alone. Those cells are zero up to the furthest column it
has computed (the scan that moved `end` left of them saw them zero) and the untouched seed row
derived from `h0` beyond it, and one of them is read again when the band grows by two columns
in one row. A lane scored alone usually has a column range equal to its own band, so it does
the same.

In a group, another lane can widen the range past a lane's tail (rarely a lane's own band clamp
does it when the pair is alone), and the masked stores then treated the extra columns
differently from the scalar code. They zeroed the lane's seed-row
cells right of its tail, so a later regrowth read 0 where the scalar code reads the seed. The
mask was also inclusive at the tail, so the kernel computed the column the scalar code never
does and stored its vertical-gap value where the scalar code stores 0. A pair's
`gscore`/`gtle` (more rarely `score`, `tle`, `qle` or `max_off`) could therefore change with the
pairs it was batched with, in both kernel widths. `smithWaterman512_16` also assigned the next
row's column range before the per-lane head and tail scans, so a lane's tail scan could start
past its own band, at a column another lane had added or, for a lane with a high seed score,
at its own seed row (possibly even with the pair scored alone).

The fix keeps the `H` zeroing stores, which agree with the scalar code wherever it can read
them, and adds two writes. The gap store is zeroed from column `tail` on, using the mask the row
maximum already uses (left of `head` it is no longer masked: `head` only moves right, so a
lane never reads those cells as part of its band again). At the start of a row, a live lane whose band grows by two columns past
the furthest column it has reached gets the seed value (and a zero gap) written back at the one
column that row reads beyond its old band; that test fires on few rows, and a scalar loop over
the lanes that need it does the write. The `smithWaterman512_16` range assignment moved to the
row start, as in the other kernels. In the 128-bit (NEON and SSE) kernels and the AVX2 8-bit
kernel the gap store drops a redundant mask OR per masked cell; in the AVX2 16-bit and AVX-512
kernels its operation count is unchanged. Every lane now returns what it returns scored alone, which is
the scalar result, on every tier (`gscore`/`gtle` only as the callers read them in the 8-bit
lane-compaction drivers since their exact lane stop's clip-bound arm: see
[Equivalence](equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture)).

The coupling needs a highly divergent pair, whose band shrinks and then regrows by two columns
in one row, next to a wider pair. In generated 8-bit batches with 0 to 70 % mismatches, each
pair also scored next to a full group of perfect-match partners, the previous kernels changed
the result of about 0.04 % of pairs with their grouping (18 of 41,096 random-scoring pairs, the
same count on the NEON, SSE4.1, AVX2 and AVX-512BW tiers), and of none of 119 k pairs with at
most 25 % mismatches. On real
data no record changed: on a 5 M-pair WGS slice (HG00096, 2×150 bp) and a 5 M-pair WES slice
(HG00100, 2×76 bp) against hg38, `-t 16 -K 160000000`, built with clang 19, the alignment
records (header excluded) were md5-identical to the previous build on Graviton 4 (NEON) and on
AMD EPYC 9R45 (Zen 5, AVX-512BW; the WGS slice also with the AVX2 tier forced), with the default
options and under `--compat=bwa-mem2` and `--compat=bwa-mem` (about 10.1 M records each).
bwa-mem2 v2.2.1's kernels have the same store, trim and scan structure. Its 128-bit kernels,
built unmodified for arm64 and run on generated pairs the same way, returned a
grouping-dependent result for 29 of 245 k 8-bit pairs and 12 of 49 k 16-bit pairs, so its own
output on such pairs depends on its batch composition and SIMD tier. bwa-mem3 never reproduced
bwa-mem2's grouping (its sort key, lane widths, batch sizes and the extension-DP dedup differ),
so the fix applies under both `--compat` targets as well; see [Equivalence](equivalence.md#divergences-that-are-latent-opt-in-or-per-architecture).
Pinned by `test/unit/test_bandedswa_lane_indep.cpp`, which scores pairs that were coupled in
the old kernels (among them a 16-bit pair with `len1=8 len2=28 h0=29 w=20`) next to a full
group of wide partners, and generated batches in several groupings, on every tier the host
supports, and requires every pair to equal its scalar result (8-bit results as the callers read
them: `gscore`/`gtle` exact unless both are clipped; a negative seed on the 8-bit
kernel, where the vector and scalar seeding differ as described under PR #528, must equal its
result scored alone). It fails without the fix.

## 8-bit banded-SW z-drop gates at huge gap extends (PR #579)

The 8-bit extension kernels test z-drop once per row as `drop - dif > zdrop`, where `dif =
|drift| * e` (the gap extend on the side the drift points to) is formed in `int32`. Several
kernels skip that test on rows where no lane has `drop > zdrop`: the Apple-silicon per-row
epilogue gate, the AVX2 and AVX-512BW epilogue skips (PR #494) and their lane-compaction
drivers, and the lean NEON row and NEON compaction driver (PR #564). That condition is
necessary for a lane to die only while `dif >= 0`. `-E` accepts gap extends up to `INT_MAX`,
and with an extend near that the product wraps, so the ungated test can kill a lane at a drop
that does not exceed `zdrop`. A gated kernel then kept the lane alive and reported a longer
extension than the ungated 8-bit kernels (the x86 128-bit tiers, and the NEON kernel on Linux
arm64 before PR #564), so a record could differ between platforms and tiers. PR #564 made the
lean NEON row step aside for such extends; this change does the same for the Apple-silicon gate
and the four x86 skips: when either gap extend is negative or above `INT32_MAX / (4 * 1088)`
(493447), they run the test on every row.

Reachable only with an explicit `-E` above 493447 (a `-A` large enough to scale the default
`-E` that far is outside the 8-bit route's score envelope); the default `-E 1` and any
realistic scoring are inside the bound, where every gate is unchanged, so default output is
byte-identical by construction. On Linux arm64 the kernel instructions are unchanged (only two
`assert` line-number constants move). Pinned by `test/unit/test_bandedswa_zdrop_wrap.cpp`
(directed pairs a gate without the guard changes, checked on every CI tier, AVX-512BW where the
runner has it) and by the lean-versus-original cases of
`test/unit/test_bandedswa_row_lean.cpp`, which now also run on macOS against the Apple gate.

## x86 `kswv` scored a `-` query base by its SIMD lane group (PR #636)

`nst_nt4_table` encodes a FASTQ `-` as 5, and `matesw_orient` passes a forward-oriented mate's
codes to the mate-rescue kernels unchanged (a reverse-oriented mate maps every code of 4 or more
to `N`), so a `-` reaches `kswv` as query code 5. The AVX2 and AVX-512BW 8-bit kernels padded
each lane's query tail, `[len2, quantum)`, with `DUMMY5 = 5` too, and since [PR #324](https://github.com/fg-labs/bwa-mem3/pull/324) they run
the "is this the pad?" compare and blend only from the group's `jdummy` column on: the first column at which any lane of the group pads, which depends on the other
lanes' query lengths. A `-` left of `jdummy` was scored from the substitution table (`w_ambig`
against A/C/G/T), and one at or right of it as pad (a zero delta). Which of the two a given `-`
got depended on which rescue jobs shared its group, and so on the input order, the batch
boundaries, without `-K` the thread count, and the x86 tier. The NEON kernel pads with
`NEON_QPAD8 = 16`, which no query byte can take, and always table-scored the `-`. Separately,
the AVX-512BW 16-bit kernel's score table held 0 at the entries only a `-` query base reaches,
where the AVX2 and NEON 16-bit tables hold `w_ambig`.

The x86 8-bit kernels now pad with `X86_QPAD8 = 6`, which no query byte can take, so the pad
test still cannot fire left of `jdummy` and a `-` is table-scored at every column, as on NEON.
The AVX-512BW 16-bit table is built like the AVX2 and NEON ones. A `-` in a forward-oriented
rescued mate now scores the same in every lane group, and the AVX2, AVX-512BW and NEON
`kswv` kernels, 8- and 16-bit, all score it `w_ambig` against a reference A/C/G/T. Against a reference `N` the 8- and
16-bit kernels still disagree: the 8-bit codes give `5 ^ 4 = 1`, which reads `w_mismatch` on
every architecture, before this fix as after it, and the 16-bit codes give `5 ^ 15 = 10`, which
read `w_ambig` on AVX2 and NEON before this fix and on every tier after it (the AVX-512BW 16-bit
table held 0 at entry 10, which this fix changes to `w_ambig`). The 8-bit case is left to
[#639](https://github.com/fg-labs/bwa-mem3/pull/639), which reads a `-` as `N` everywhere. With #639 in place no query byte reaches `kswv` as 5, so this fix changes no output there; it
stays as hardening that keeps the `jdummy` elision's precondition true for every query byte. Without
#639, the fix can change the rescue score, and through it whether the rescue succeeds, the rescued
record's `AS`, the pairing and `MAPQ`, on x86 only. For every other input the `kswv` results are byte-identical by construction: the pad
occupies the same columns as before and only the value marking it changed, and the 16-bit table
entries that changed are reached only by a `-` query base or on a reference pad row, where any
value at or below 0 gives the same bytes. bwa-mem2 v2.2.1 runs the pad test on every column, so
it always scores a `-` as pad on x86; bwa-mem3 did not reproduce that before either (only in
groups whose `jdummy` was left of the `-`), and the fix applies under both `--compat` targets.
Pinned by `test/unit/test_kswv_dash_query.cpp`, which runs `getScores8` and `getScores16` on a
mate with a `-` at column 50, in whole groups with and without a lane that pads from column 20,
and compares each lane's `kswr_t` score fields (`score`, `te`, `qe`, `score2`, `te2`) with
scalar `ksw_align2` over a matrix whose `-` column is `w_ambig`. It checks only those `kswv`
score fields, not mate orientation, rescue selection or the resulting records; the 8-bit case fails on the AVX2 and
AVX-512BW tiers without the fix, and the 16-bit case on AVX-512BW.

## `--meth` pair with a negative-score end on aarch64 (PR #659)

`mem_pair` packs each pairing candidate's score into the high 32 bits of a `uint64_t` sort key
and read it back with `y >> 32`, which zero-extends. Upstream never sees a negative score, but
under `--meth` the seed is rescored in original space against the per-strand matrix, so a seed
whose converted-space match hides penalized cells scores below zero and its extended region keeps
that score. Read back zero-extended, a negative score became about 4.29e9, and the `int`
conversion of the pair score overflowed, which is undefined. x86-64 builds produced `INT_MIN`,
which clamps to 0, so the candidate never paired. aarch64 saturated to `INT_MAX`, so the read
paired; its single-end `q_se = raw_mapq(score - csub)` came out negative and was written as
`MAPQ` 191 or 209 (the low byte of a negative number), and `AS:i` was dropped because the score
was negative.

The fix reads the scores back signed and scores any candidate with a negative-score end as 0, on
every target. That is the value x86 builds produced. The candidate is still counted toward the
runner-up pair score and the near-pair count, as it was on x86, so a real pair beside such a
candidate keeps the `MAPQ` it had on x86. The same line also stops converting a non-finite pair
score: an insert size far enough into the tail underflows `erfc` to 0, and the conversion of
`log(0) = -inf` is undefined. It is now 0, which both architectures already produced.

Scope: **`--meth` paired-end on aarch64 only.** Without `--meth` no region scores below zero, so
that output is byte-identical by construction, and x86 `--meth` output is byte-identical because
the fix defines the value x86 already produced. On real TAPS data (NovaSeq X 2x151, five samples
including GIAB HG001/HG002, 2 M pairs each, `--meth=taps`, hg38, Apple silicon) the previous
release wrote `MAPQ` above 60 or no `AS` on 2.6–3.2% of reads, and those were exactly the reads
the fix changes. Pinned by `test/unit/test_mem_pair_negative_score.cpp`, which fails on aarch64
without the fix.

## `--meth` seed prune lost the primary-assembly hit of a read from an ALT copy ([#908](https://github.com/fg-labs/bwa-mem3/issues/908), [#1023](https://github.com/fg-labs/bwa-mem3/pull/1023))

Reported in [#908](https://github.com/fg-labs/bwa-mem3/issues/908) (item 31) and first addressed
in [#962](https://github.com/fg-labs/bwa-mem3/pull/962) by @BenjaminDEMAILLE, whose fixture pins
it.

`--meth` turns on the `--meth-seed-prune=spec30` seed prune by default. The prune keeps each
read's longest seed and drops short seeds that hit more than one place. A read from an ALT copy
matches it exactly, so its longest seed is the ALT one, while the seeds it shares with the
primary assembly can all be short: the prune dropped them, and the primary hit was never found.
With an ALT copy at about 2% divergence that `.alt` lists without a lift, both ends of a pair
from it went to the ALT at `MAPQ` 60 with `XS:i:0` instead of chr1 (`pa:f`) with the ALT hit as
a secondary record; `-j` gave `MAPQ` 60 with no `XA` entry for chr1 instead of 43 with one; and
`--alt-project primary` wrote both ends unmapped (`77`/`141` with `OA:Z`).

The prune stays on. On an index with a `.alt`, a read whose pruned alignment is left with a live
ALT hit, one that no primary-assembly hit of equal or higher score overlaps on the read by at
least `mask_level` (half by default) of the shorter of the two, is aligned again without the prune, with its
mate, also under `-j`. The test is made on the read's own hits after extension and deduplication,
before `--alt-project` and before mate rescue: no template is written from an alignment whose
hits at that point included a live ALT hit unless it was aligned without the prune. An ALT hit
that mate rescue adds later does not trigger the realign. With `-I` pinned each template's
records therefore equal those of the bare prune or of `--meth-seed-prune=off`.
`BWAMEM3_METH_PRUNE_ALT_REALIGN=off` restores the bare prune for A/B. The
[features note](features.md#with-alt-contigs-the-prunes-alt-realign) has the rule in full.

Scope: **`--meth` with a seed prune, on an index with a `.alt` only**, and there, with `-I`
pinned, only the realigned templates. Without `-I` the realigned templates' regions also feed the
insert-size estimate, which sets the proper-pair bounds of every pair in the batch (and, where an
automatic `--extend-mate-concordant` window caps chains, as under `--fast`, the next batch's
window), so a template that was not realigned can change too. Without a `.alt`, and on every non-`--meth` run, nothing is realigned, so output is
byte-identical by construction. In the features note's run (an EM-seq library, 5.18 M read pairs
of up to 75 bases, hs38DH; Apple M3 Ultra, arm64 NEON tier, Apple clang 21, `-t 16`), 0.24%
of reads are realigned, for 25.8 s wall against 25.6 s without the realign, and the pairs with a
primary record on an ALT contig that `--meth-seed-prune=off` places on the primary assembly go
from 97 to 0. Pinned by the
seed-prune block of `test/regression/meth_alt_project.sh` and by
`test/regression/meth_seed_prune_alt.sh`, both of which fail without the fix, and by
`test/unit/test_meth_alt_live.cpp`.

## Mate rescue lost hits in a lane group with a window longer than 32767 rows ([#810](https://github.com/fg-labs/bwa-mem3/issues/810))

The batched mate-rescue kernels (`kswv`, 8- and 16-bit, every tier) score a group of rescue jobs
at once and take the group's row count, the length of its longest window, as a 16-bit integer. A
rescue window is as long as the proper-pair insert-size range for its orientation (upper bound
less lower bound) plus the read length, so with a wide distribution a window has more than 32767
rows. The count a group then ran was that length cast to a signed 16-bit integer: negative, so no
rows ran and every rescue in the group came back empty, for a window of 32,768 to 65,535 rows
(and whenever the length mod 65,536 is 32,768 or more), and otherwise a truncated count, so every
hit past that row was lost. Either way the group's other jobs lost their rescues too, including
those whose own window was short. bwa's scalar `ksw_align2` has no such limit, and bwa-mem2
v2.2.1 runs the scalar path too except on AVX-512BW, which uses the same kernel. Which windows
share a group depends on how reads are grouped into work items, and the last items of the input
are split by thread count, so the output also depended on `-t`.

The kernels also kept each job's score2 exclusion zone, its best row plus or minus the score over
the largest match score, in 16 bits. On a window of at most 32767 rows whose best hit ended within
that distance of row 32767, the zone wrapped, excluded nothing, and a weaker hit inside it (or the
best hit itself) could be reported as score2 (`XS`, and through it `MAPQ`).

The kernels now take the row count as a 32-bit integer, read each job's best row, still a 16-bit
lane, as unsigned, which is exact up to `KSWV_MAX_LEN1` (65535) rows, and keep the score2 zone in
32 bits. A longer window (an insert-size bound far beyond ordinary libraries, for example an
explicit `-I`, or a very long mate) and a mate of more than 32,752 bases, which the kernels' 16-bit
column count cannot hold once padded, run the scalar `ksw_align2` over the whole window, as bwa
does. A window whose row count plus the mate's length is more than 32768 runs on the kernels only
where that gives `ksw_align2`'s result whatever else is staged: at any insertion gap open
(at `-O x,0` such windows kept the scalar route until [#896](https://github.com/fg-labs/bwa-mem3/issues/896) (PR [#898](https://github.com/fg-labs/bwa-mem3/pull/898))
removed that eligibility term, once [#886](https://github.com/fg-labs/bwa-mem3/pull/886) had made
`ksw_align2` exact there; output is unchanged by it), with a mate short enough that no 16-bit score can
saturate, with insertion and deletion costs that fit the selected byte or word gap representation
(since [#895](#mate-rescue-gap-costs) a condition on every window), and not narrowed
by `--rescue-kmer`; a window of more than 32767 rows also needs room in
the current rescue round's staging budget (`BWA3_RESCUE_LONG_STAGE_MB`, see the knob table in
[performance](performance.md)). Every other such window runs `ksw_align2` over the whole window, as
it did before this change. So the route never changes the scalar result, on every path (default
and both `--compat` targets). At `-O x,0` the scalar scores can now be higher than bwa's because
`ksw_align2` no longer misses stripe-crossing insertions (see the section below); at default scoring
they match bwa's and bwa-mem2's on every tier but AVX-512BW, where bwa-mem2 v2.2.1 loses the same
rescues or crashes. Only runs whose proper-pair range plus twice the read length
passes 32768 (a range of about 32.5 kb for 2x150 reads, less for longer reads) have such windows;
this change leaves every window at ordinary insert sizes unchanged (the next section changes a few
of them: jobs whose 16-bit score can pass 32767). Reported on interleaved targeted sequencing
reads of the chr10 centromeric satellite (an RF proper-pair bound of 34 kb on hg19), where 0.18.0
differed from bwa 0.7.17 on about a fifth of the pairs; after the fix the output there matches bwa
0.7.17 (see the issue for the measurement). Pinned by `test/regression/rescue_long_window.sh`
(whole runs on windows on the kernels, past the staging budget and past `KSWV_MAX_LEN1`, at default
scoring, at `-O x,0` and under `--rescue-kmer`, which compare staging budgets byte for byte, and on
32767-row windows whose best hit ends where the old zone wrapped, which assert `MAPQ` 60 and an
`XS` below `AS`), `test/integration/test_kswv_long_window.cpp` (every kernel result field against
`ksw_align2` on windows of up to 65535 rows, at default scoring and at `-O x,0` on mates carrying
insertions) and `test/unit/test_kswv_score2_zone_limit.cpp` (the
same on windows near 32767 rows whose zone passes row 32767, and the routing predicates), which
fail without the fix.

## Scalar local SW missed stripe-crossing insertions at an insertion gap open of 0 (PR #886)

`ksw_align2`'s striped kernels, `ksw_u8` and `ksw_i16`, finish each target row with a lazy-F
loop that carries the insertion score F down the query stripes until it can no longer raise H.
It stopped once no lane's carried F, less `e_ins`, beat `H - (o_ins + e_ins)`, with H read back
after the carried F had already raised it. With `o_ins > 0` that is the same test as against the
H stored before the raise. With `o_ins = 0` (`-O x,0`) it holds with equality right after F raised
H, so the loop stopped before F crossed into the next stripe, and an alignment whose best path
runs an insertion across a stripe boundary was scored low (or got a different end or second-best
score). The stop test now compares against H as stored before this pass's carried F raises it
(the main loop's H, or one an earlier pass raised): that H's own F was already carried forward,
so the carried F has nothing left to add once it no longer beats it. kswv and the banded rescue kernels already scored these alignments
exactly.

`ksw_u8` tests the stop condition (the saturating `F - (H - (o_ins + e_ins))` is zero in every
lane) as a saturating subtract plus `ptest` on NEON, SSE4.1 and AVX2, and as compare plus
movemask in the AVX-512BW build, where that form measured faster on Sapphire Rapids. Measured on
20,000 synthetic mate-rescue pairs per read length through `ksw_align2` (genomic `--meth`
scoring) against `main` (clang 19, 100/150/250 bp, median of 5 interleaved rounds): +17% to +21%
at 100 and 150 bp and +4.8% at 250 bp on Graviton4, +0.1% to +6% on Zen 3 and on Sapphire Rapids
at SSE4.1 and AVX2, -0.3% to +0.5% at 100 and 150 bp and +2.3% at 250 bp on Sapphire Rapids at
AVX-512BW, and -0.6% to +0.8% on Zen 4 (-0.5% to -1.7% at AVX-512BW, a tier whose `--meth`
rescue runs on kswv; on default paired-end short reads `ksw_u8` runs only for the inline lazy
`score2`, about 0.5% of paired-end CPU).

Scope: **`-O x,0` only when insertion gap costs fit the kernel's unsigned lane** (any deletion
open, an insertion open of 0). At a positive insertion open the stop decision is the same test
as before, lane for lane, so output is byte-identical by construction, as long as `o_ins + e_ins`
is below 256 on the 8-bit kernel, 65536 on the 16-bit one. Larger gap costs wrap in the lane;
positive-open output can change there too, and this fix does not correct that pre-existing
wrapping. Upstream bwa and bwa-mem2 have the same kernels and keep the early stop, and the
fix applies under both `--compat` targets. bwa runs every mate rescue through these kernels, and
so do bwa-mem2 v2.2.1's builds below AVX-512BW (its AVX-512BW build rescues on batched kswv
kernels), so at `-O x,0` bwa-mem3's mate rescue can differ from them, `--compat` included, where a
mate's best rescue alignment has an insertion that continues at least two query bases past a
stripe boundary (the old stop still scored the first base past it). That was already true of
its kswv rescue before this fix. It is an upstream bug, kept as a documented divergence rather
than reproduced ([#987](https://github.com/fg-labs/bwa-mem3/pull/987); see
[Equivalence → Where `--compat` output differs from its target](equivalence.md#compat-exceptions)).
The callers that can change with this fix:

- `--meth` scalar mate rescue (the default on the x86 tiers without freed-cell kswv kernels, and
  `BWAMEM3_METH_BATCHED_RESCUE=0` elsewhere), which now matches the batched kswv rescue at
  `-O x,0` too. On 200k synthetically converted WGS pairs (HG00096, hg38, Apple silicon, NEON, clang 21) at
  `--meth -O 6,0` with the scalar rescue, 8,973 of 400,542 records changed, and the output is now
  byte-identical to the batched rescue's, which it differed from on those same records before.
- the `--meth-mapq conversion-blind` reprice of a rescued mate;
- `mem_seed_sw`, the short-seed screen, which at default `-W` runs only on reads longer than 724 bp;
- mate rescue on a window kswv cannot hold, with or without `--meth` (`kswv_window_fits`
  false: more than 65535 rows, or a mate of more than 32,752 bases), on a job whose 16-bit
  score can pass 32767 (`kswv_i16_score_fits` false), on a job whose gap costs do not fit the
  selected byte or word width (`kswv_gap_costs_fit` false, see [#895](#mate-rescue-gap-costs)),
  and on a window whose rows plus the mate's length pass 32768 that the long-window eligibility
  gate keeps scalar (see the section above; until [#896](https://github.com/fg-labs/bwa-mem3/issues/896) (PR [#898](https://github.com/fg-labs/bwa-mem3/pull/898))
  that was every such window at `-O x,0`).

Every other non-`--meth` mate rescue runs on kswv, so default paired-end and single-end output of
short reads at ordinary insert sizes is unchanged by this fix at `-O x,0` as well (paired-end
mate rescue already differed from upstream there, see above; byte-identical to the previous build on 1M HG00096 WGS pairs against hg38, PE and SE,
Apple silicon, NEON, clang 21). Lazy rescue
`score2`, kept off at `-O x,0` while this defect stood (#868), runs there again since [#887](https://github.com/fg-labs/bwa-mem3/pull/887). Pinned
by `test/unit/test_ksw_open0_lazy_f.cpp`, which checks `ksw_align2`'s 8-bit kernel against kswv
and its 16-bit kernel against kswv's 16-bit kernel, field for field (score, ends, starts and
second-best), with kswv checked against an
exact Gotoh local alignment, at insertion opens of 0 and above; without the fix 102 of its 300
pairs differ at `-A1 -B4 -O6,0 -E1,1` on the 8-bit kernel, and 30 of 150 on the 16-bit one.
`test/regression/meth_rescue_batched_identical.sh` checks the scalar and batched `--meth` rescue
agree end to end at `-O 6,0` on rescue mates carrying insertions; it fails without the fix.

## Mate rescue wrapped a 16-bit score on a short window ([#890](https://github.com/fg-labs/bwa-mem3/issues/890)) {#mate-rescue-i16-saturation}

The 16-bit batched mate-rescue kernels (`kswv`, every tier) add scores with wraparound, where bwa's
scalar `ksw_align2` saturates at 32767. A rescue job's score can pass 32767 only when its mate is
long enough at a large enough match score: `len2 * A > 32767`, which never happens at the default
`-A 1` (the kernels hold mates of at most 32,752 bases) and needs a mate of 16,384 bases or more
at `-A 2`, 10,923 at `-A 3` and 6,554 at `-A 5`. On such a job the kernel's diagonal term wrapped
negative, so the cell fell back to its gap-state score and climbed again; the kernel then reported
a different best score or end row (often a later row, at up to 32767), where `ksw_align2` reports
32767 at the first row that reaches it, and the rescued mate got a different end, start, CIGAR and
`XS`, or no rescue at all. The routing for windows whose rows plus the mate's length pass 32768
already kept such jobs on `ksw_align2` (see the long-window rescue section above); a shorter window still went to
the kernels. By inspection of its source (not measured), bwa-mem2 v2.2.1 has the same wraparound:
its batched rescue, built only for AVX-512BW, adds the 16-bit substitution scores with a wrapping
add.

`mem_matesw_batch_pre` now runs `ksw_align2` over the whole window, as bwa does, on every job whose
16-bit score can pass 32767 (`kswv_i16_score_fits`), whatever its window length; under
`--rescue-kmer` that includes a narrowed short window, which then loses its narrowing. The bound is
exact for the kernels: each query column adds at most the largest substitution score, the pad
columns past the mate add 0, and the gap states never exceed the cell they open from, so a job
within it cannot wrap and still runs on the kernels (when its gap costs also fit the selected
width; see [#895](#mate-rescue-gap-costs)). Output changes only for such jobs, and there
it matches bwa 0.7.19 (measured on a generated fixture at `-A 5`, see
[equivalence](equivalence.md)); default scoring is byte-identical by construction, since at `-A 1`
every mate the kernels hold is within the bound. At `-O x,0` such a job now gets the scalar scores corrected by
[#886](https://github.com/fg-labs/bwa-mem3/pull/886): within that fix's unsigned-lane gap-cost
bounds, stripe-crossing insertions are exact and can score above upstream bwa (see the scalar
local SW section above). Pinned by
`test/regression/rescue_i16_saturation.sh` (whole runs at `-A 10` with 4,000-base mates, where
short windows must give the same output as a reference that runs every job on `ksw_align2`),
`test/unit/test_kswv_i16_saturation.cpp` and `test/integration/test_kswv_i16_saturation.cpp`
(every field of each job the routing batches against `ksw_align2`, at `-A 50`, `-A 5` and `-A 2`,
symmetric and `--meth` freed-cell, and at `-A 7`, where an admitted job scores exactly 32767),
which fail without the fix.

## Mate rescue accepted unsafe gap costs on short windows ([#895](https://github.com/fg-labs/bwa-mem3/issues/895), [#897](https://github.com/fg-labs/bwa-mem3/pull/897)) {#mate-rescue-gap-costs}

The batched mate-rescue kernels (`kswv`) hold gap costs at the width `matesw_use_u8` selects for
the job. The 8-bit kernels keep each open-plus-extend constant in a byte, so a sum above 255
truncates (`-O 6 -E 250` gives 0, a free gap open). The 16-bit kernels subtract gap costs with
wraparound; a gap state opens at no less than `-(open + extend)` and its next extension reaches
`-(open + 2 * extend)`, so each gap needs `open + extend <= 32767` and
`open + 2 * extend <= 32768` (`-32768` itself is representable), or a negative state wraps
positive and invents a score. `mem_matesw_batch_pre` checked these bounds only on windows whose
rows plus the mate's length pass 32768; a shorter window, every window at ordinary insert sizes,
went to the kernels at any cost.

`kswv_rescue_admits` now checks them (`kswv_gap_costs_fit`, summed in 64 bits) on a window of any
length, before the short-window shortcut, at the final width, including a short mate whose score
or bias selects the 16-bit path. A job that fails runs `ksw_align2` over the full window, as bwa
does, also under both `--compat` targets and `--meth`, and without its `--rescue-kmer`
narrowing. This gives the scalar result, which is not an exact affine-gap score where
`ksw_align2`'s own unsigned gap constants overflow (an 8-bit sum above 255, a 16-bit one above
65535).

Output can change only at those costs, never at the defaults: through the rescued mate's position,
CIGAR, `AS`/`XS`, pairing and `MAPQ`. Runs whose gap costs fit the selected width keep their
routing and output by construction. The row and query capacity, score-saturation, long-window
zero-insertion-open, narrowing and staging-budget restrictions are unchanged. Pinned by
`test/regression/rescue_gap_costs.sh` (whole runs on short windows at `-O 6 -E 20000` and
`-O 6,6 -E 1,20000`, against a reference that runs every job on `ksw_align2`, and under `--meth`
at `-O 6 -E 250` and `-O 6,6 -E 1,250`, against the scalar `--meth` rescue on the same windows,
each with and without `--rescue-kmer`; before the fix every comparison failed on Apple M1 Max
(NEON), clang 21, with 12 or 13 of the 24 read 2 records differing in each),
`short-window rescue admits only representable selected-width gap costs` in
`test/integration/test_kswv_long_window.cpp` (every result field of each admitted job against
`ksw_align2`, both widths, FScan on and off, partial lane groups and the `--meth` freed-cell
matrices where the tier has them) and the unit boundary gate
`kswv_rescue_admits checks selected-width gap bounds on short and long windows`.

## `-B 128` scored a mismatch as 0 in the 128-bit 8-bit extension kernel (PR #986) {#bsw8-mismatch-128}

`-B` accepts an effective mismatch penalty up to 128, which the `int8` substitution matrix stores
as -128. The 128-bit 8-bit extension kernel split each score into a bonus `max(s, 0)` and a penalty
`max(0 - s, 0)`; in a signed byte `0 - (-128)` wraps back to -128, so the penalty was 0 and a
mismatch cost nothing. That kernel runs only on arm64 (NEON). The x86 sse41, sse42 and avx kernel
tiers compile the same split, but `mem` refuses to run any tier below AVX2 (the build and runtime
floor since the pre-AVX2 mate-rescue path was removed), so no x86 run reached it. The NEON kernel
adds the signed score directly, which subtracts 128, but mapped -128 to 0 on purpose to keep the
split's result. The scalar and 16-bit kernels, the AVX2 and AVX-512BW 8-bit kernels and bwa
subtract the full 128. At `-B 128`, 1,599 of 2,000 simulated 150 bp reads (about 1% mismatches)
on a 100 kb GRCh38 chr20 slice came out differently from bwa 0.7.19 on columns 1-11, and 3,261 of
4,000 records as pairs (Apple M1 Max, arm64 NEON tier, Apple clang 21), for example `150M NM:i:1`
where bwa clips the mismatch (`1S149M`).

The split now takes the penalty as `pos - s`, as the AVX2 kernel does, which read unsigned is 128
for -128, and the aarch64 remap of -128 to 0 is gone. Output changes only on arm64 at an effective
`-B 128`: x86 runs the AVX2 or AVX-512BW kernel, which already subtracted 128, and the two forms
agree on every other score, so `-B 127` and below, the default included, are byte-identical by
construction. On the set above, single-end and as 2,000 simulated pairs from the same slice, the
arm64 output at `-B 128` now equals `BWAMEM3_DISABLE_BSW8=1` and bwa 0.7.19 on columns 1-11 (the
mandatory SAM fields). That paired-end agreement holds for this set, not in general: at `-B 128`
bwa's own 8-bit mate rescue (`ksw_u8`, whose score offset is 128 there) stops early once its best
score reaches 127, so a rescued mate's `XS` and `MAPQ` can still differ from bwa on other inputs;
this fix does not change that. Pinned by
`test/unit/test_bandedswa_asym.cpp` (`getScores8` against the scalar oracle at -128 in each matrix
arm, lane compaction off and on: the 128-bit kernel on arm64, the build's AVX2 or AVX-512BW
kernel on x86) and `test/regression/mem_extend_cli.sh` (`-B 128` clips a mismatch three bases
from either end of the read, on both strands).

## An empty read was written with an empty SEQ column (PR #1008) {#empty-read-seq}

A read with no bases (as trimmers leave) was written in SAM text as
`empty 4 * 0 0 * * 0 0 <empty> *`: an empty SEQ column, where SAM requires `*` or at least one
base. bwa 0.7.19 and bwa-mem2 v2.2.1 write the same empty column. `--bam` already stored it as
`*`, so the two containers disagreed. Readers split on this: htslib (`samtools view`) accepts the
record and reads SEQ as `*`, but htsjdk's SAM text reader rejects it under strict validation,
Picard's default, with `SAMFormatException: ... Empty field at position 9 (zero-based)`, so
`picard SamFormatConverter` or `ViewSam` stops at the first empty read
(`VALIDATION_STRINGENCY=LENIENT` only warns).

`mem_aln2sam` now writes `*` for SEQ when the read has no bases, as it does for secondary records;
QUAL was already `*`. Only empty reads change, in SEQ alone: an unmapped read, or the empty end of
a pair, keeps its FLAG, RNEXT, PNEXT and TLEN, and every read with bases is byte-identical by
construction, since the new condition is the read's length. Measured on 2,000 simulated 150 bp
pairs on a 1 Mb synthetic reference with 15 empty reads in each file (30 empty ends; single-end,
paired-end, and both under `--compat=bwa-mem` and `--compat=bwa-mem2`), and on FASTA reads with two
empty records against `test/fixtures/phix.fa` (default and both `--compat` targets), on an Apple M1
Max (arm64 NEON tier, Apple clang 21): the SAM minus `@PG` differs from the previous build only in
the SEQ column of the empty reads, and `--bam` output is unchanged. This applies under both
`--compat` targets too, so for empty reads they no longer match bwa and bwa-mem2 byte for byte. The
reader behavior above was checked with Picard 3.5.0 and samtools.

Pinned by the empty-read legs of `test/regression/mem_io_cli.sh`: a single-end empty read (FLAG 4,
no position, SEQ and QUAL `*`), and pairs with an empty read 2 beside a forward and a
reverse-strand read 1, an empty read 1 beside a mapped read 2, and both ends empty (SEQ and QUAL
`*` on the empty ends, FLAG and the mate fields as before), also under `--compat=bwa-mem` and
`--compat=bwa-mem2`; `--bam` decodes to the same SAM text.

## A non-`@` line of the `.hdr`/`.dict` sidecar was copied into the header (PR #1011)

`mem` picks up the index's `<prefix>.hdr` / `<baseprefix>.dict` sidecar and copied every line of it
into the output header. A comment such as `# made by a tool` in `ref.fa.hdr` became line 2 of the
SAM: `mem` exited 0 and `samtools view` then failed with `Parse error at line 2`, while `--bam`
refused the same sidecar at startup, and `mem --meth`, which reads the original reference's sidecar
through the same loader, failed when its writer opened.

The sidecar loader (`bwa_load_hdr_from_index`) now skips a UTF-8 byte-order mark at the start of
the file, removes CRs, and then keeps only lines whose first byte is `@`. The `-H FILE` reader
already dropped non-`@` lines, but it keeps CRs and a byte-order mark, so a CR- or mark-led line
differs between the two. Such a sidecar now gives a readable SAM, `--bam` accepts it, and `--meth`
runs. A sidecar whose every line starts with `@` (a `.dict` from `samtools dict`, say) gives
byte-identical output, as does every run without a sidecar, by construction: the loader returns the
same text for such a file, and nothing else changed. A blank line between records is a non-`@` line
too: it used to be copied and is now dropped. A sidecar with no `@` line at all now counts as none,
as an empty one already did, and a `<prefix>.hdr` like that still hides `<baseprefix>.dict`, again
as an empty one does. `--compat` ignores
the sidecar, so its output is byte-identical; bwa 0.7.19 has no sidecar at all.

Dropping lines could hide a malformed record that used to fail loudly: an `@SQ` behind a stray
space would vanish from the header, and plain SAM output would leave its reads without a contig.
So, at the default verbosity, the loader warns once per file, naming it, with the count and the
first line number, when a dropped line starts with `@` after leading spaces, tabs or byte-order-mark
bytes. It also warns when a non-blank `.hdr` with no `@` line hides an existing `.dict`, and when
reading the sidecar fails, which now gives no sidecar instead of a truncated one. Comment and blank
lines are dropped silently, as the `-H FILE` reader drops them.

Pinned by the `sidecar comment` and `sidecar BOM` cases of
`test/regression/sam_bam_header_parity.sh`, the sidecar subcases of the `mem_io header: the index
sidecar is <prefix>.hdr or else <baseprefix>.dict` case in `test/unit/test_mem_io_header.cpp`, and
the comment-line case of `test/meth_sidecar_enrich_test.sh`.

## The `@HD` of a `.dict` sidecar replaced `SO:unsorted GO:query` (PR #1043)

The header records of the index's `<prefix>.hdr` or `<baseprefix>.dict` sidecar go into `mem`'s
output, and `@HD` was taken from either one ahead of the default. A `.dict` is a sequence
dictionary: it describes the reference and holds no reads, so its `@HD` says nothing about the order
of the output. Picard's `CreateSequenceDictionary` writes a bare `@HD VN:1.6`, so a reference with a
Picard `.dict` beside it lost `SO:unsorted GO:query`, although the output is always grouped by
query. Tools that read `GO` then treat the output as ungrouped: fgbio, for one, sorts such input
again or refuses it, depending on the tool.

The rule came with the port of [lh3/bwa#348](https://github.com/lh3/bwa/pull/348), whose manual page
says that an `@HD` in the file should include `SO:unsorted GO:query`. That holds for a `.hdr`
prepared for the aligner, but not for a `.dict` that another tool wrote.

The sidecar loader (`bwa_load_hdr_from_index`) now drops `@HD` from a `.dict` and keeps its other
records, so `M5`, `UR` and the other `@SQ` tags are written as before. The `@HD` of a `.hdr` or of
`-H` is still used. Under `--meth`, a sidecar's `@HD` was already ignored. Only the `@HD` line of a
run with a `.dict` and no `.hdr` changes: alignment records are not touched, and `--compat` ignores
the sidecar.

`index --meth -p` elsewhere copies the reference's `.dict` to `<prefix>.hdr`, where its `@HD` would
still be used by `mem` without `--meth`. It now leaves the `@HD` lines out of that copy. An index
relocated by an earlier release keeps the line: delete it from `<prefix>.hdr`, or index again.

Pinned by the `.dict` `@HD` subcases of the `mem_io header: the index sidecar is <prefix>.hdr or else
<baseprefix>.dict` case in `test/unit/test_mem_io_header.cpp`, the `dict @HD` case of
`test/regression/sam_bam_header_parity.sh`, and the relocated `.dict` of
`test/regression/meth_index_output.sh`.

## `-p` split a pair at a batch boundary after an unpaired read (PR #971)

With `-p` (smart pairing), bwa, bwa-mem2 and bwa-mem3 cut a batch at the first even record count
past the batch size, and `bseq_classify` pairs reads by name inside each batch only. Once an odd
number of unpaired reads had gone by in an interleaved file, every later cut fell between two
mates: both were written as single-end records (no `0x1`, RNEXT `*`), and under `--meth` the
second mate took the read-1 conversion. Which pairs broke depended on `-t`, through the batch
size. Upstream: [lh3/bwa#403](https://github.com/lh3/bwa/issues/403).

Under `-p`, both readers (`bseq_read_fast_ex`, and `bseq_read_orig` for `--legacy-reader`) now
cut a batch only between templates. A template is what `bseq_classify` makes of the input read
from its start, pairing left to right: a read pairs with the read after it when both have the
same name and the first is not already the second read of a pair, and a read left without a mate
next to it is a single read (the third of three adjacent reads of one name; four make two
pairs). A batch ends after the first template that brings it to the batch size. If its last read
completes a pair, the cut follows it; if that read
is still waiting for a mate, the reader looks at the next record, which either is the mate and
joins the batch, or is not, and then starts the next batch (the default reader gives the record
back to its parser, `fr_fastq_unget`; the legacy reader leaves it in its `kseq_t`). The invariant:
every batch holds whole templates, so classifying the batches one by one gives each read the role
it has in the whole input, at any batch size, and no pair is split. A batch is never larger than
the template that fills it requires, with or without pairs in the input.

What changes, by input:

- **Only pairs, or no `-p`:** nothing. The cuts fall at the same reads and the alignment
  records are byte-identical (the SAM differs only in its `@PG` line).
- **`-p` with no pair at all:** the cuts move (a batch now ends at the first read that fills it,
  not at an even count), the records do not. With no pair there is no insert-size estimate, and
  a single read's default tie-break id is its index in the whole input, so nothing in a record
  depends on the cut.
- **`-p` with both pairs and unpaired reads:** the pairs that were split are now paired, and
  since the cuts move, two more things can change. The pairs of the batches on either side of a
  moved cut can change through the insert-size estimate (`mem_pestat`, fixed by `-I`). And
  default tie-break ids could change with the cut. They no longer do, except under `--compat`:
  see [the next entry](#smartpe-template-ids).

This applies under both `--compat` targets too: there, `-p` input that holds both pairs and
unpaired reads (for example after trimming dropped some mates) differs from bwa and bwa-mem2,
which split its pairs. For `-p` input with only pairs or with no pair, and for every run without
`-p`, this change adds no difference from the upstreams (other fixes in the
[changes catalog](#changes-catalog) still apply there, such as a read containing `-`).

Pinned by `test/unit/test_mem_io_reader.cpp` (hand-worked cuts and a property test over random
input with single reads, triples and repeated pairs at a sweep of batch sizes, for both readers:
the batches classify as the whole input does) and the `-p -K 300` and `-p -K 50` legs of
`test/regression/mem_io_cli.sh` (with both readers and under `--meth`; also `-p` input with no
pair, one read of it with three equal-score placements, at `-K 50` against one batch). `test/fr_fastq_diff_test.c` and the unit test give records
back to the parser at buffer sizes below a record.

## Default tie-breaks on mixed `-p` input depended on the batch size ([#1058](https://github.com/fg-labs/bwa-mem3/pull/1058)) {#smartpe-template-ids}

By default, a choice among equal-score placements is seeded with the read's position in the input
(`--tie-break index`). With `-p` input that holds both pairs and unpaired reads, that position
depended on where the batches were cut: like bwa and bwa-mem2, `mem` numbered each batch's single
reads first and its pairs after them. Another `-K`, or another `-t` without `-K`, could then make
another of a read's equal-score placements the primary, and reorder its `XA` entries.

The position now counts templates, a pair or a single read each, over the whole input
(`mem_index_id`). No cut can move it, so with the insert size fixed by `-I`, mixed `-p` input
gives the same records at any `-K`, with either reader and under `--meth`. Without `-I`, the
per-batch insert-size estimate still depends on the cuts, as for paired files.

What changes, by input:

- **Only pairs, only single reads, or no `-p`:** nothing. The template count is then the pair
  index or the read index that was already used.
- **`-p` with both pairs and unpaired reads:** reads with equal-score placements, or pairs with
  equally good pairings, can get another of them, once. The choice is among ties, but what
  follows from it can change too, as [between any two seeds](../cli/mem.md#--tie-break-str--what-seeds-equal-score-tie-breaks).
- **`--compat`:** nothing. Both targets keep the upstream numbering, so where the batches are
  the upstream's (always, when the input fits in one batch) mixed `-p` input still matches it. The
  output there still depends on `-K`, as the upstream's does.
- **`--tie-break name`:** nothing.

Pinned by `test/regression/tie_break_name.sh` (mixed input at several `-K`, both readers and
`--meth`, and against runs of pairs only and of single reads only) and
`test/unit/test_tie_break_id.cpp`.

## A stray `>`, `@` or `+` at a `--meth` seed line start broke the seed index (PR #1035) {#meth-seed-record-marker}

`index --meth` writes its converted seed FASTA wrapped at 100 bases a line and reads it back with
kseq to build the seed index. At the start of a line kseq takes `>` and `@` as a new record and `+`
as the start of a quality block. The ordinary index reads a `>`, `@` or `+` inside a sequence line
as a hole, as it does `N`; a malformed FASTA can carry one, for example after two files are joined
when the first lacks its final newline. When its offset in the contig was a multiple of 100, the
wrap put it at the start of a seed line. A `>` or `@` split the contig in two, so the seed index had
another contig count or other contig lengths than the original index: `index` exited 0, and every
`mem --meth` on that index was refused with `inconsistent contig count` and advice to rebuild, which
gave the same index. A `+` could leave the seed with no bases, and `index` failed with exit 5
(`no bases to index`).

`meth_project_and_write` now writes `N` in place of a marker that would start a seed line: a hole
at the same position, so the seed's holes sit where the original index's do, though the seed `.amb`
records `N` where the original `.amb` records the marker byte. A marker inside a seed line is
written as before. Only a reference with a marker at a seed line start changes, and each of those
changed the seed's contig count or lengths or left it with no bases, so every seed index that
`mem --meth` loaded before is byte-identical by construction. The original-alphabet index, plain
`mem`, and `index` without `--meth` are unchanged by this. kseq also drops a `\r` that ends a line,
which left a seed contig a base short when the wrap put a `\r` from inside a source sequence line at
the end of a seed line. No `\r` reaches the seed FASTA now, because whitespace inside sequence lines
is dropped before either index is built (see [below](#fasta-whitespace)); offsets here count the
bytes that remain. Checked on GRCh38 chr21 on arm64 (NEON): the nine files of
`index --meth --keep-meth-fasta` are byte-identical to the previous build's. bwa and bwa-mem2 have
no `--meth`.

Pinned by the stray-marker leg of `test/regression/meth_seed_index.sh`: `>`, `@` and `+` at seed
line starts, a `+++` run, and a `+` that starts a contig's partial last seed line, from a plain, a
CRLF and a gzipped source, give the same seed index as `N` there, and `mem --meth` loads it and
places reads on both contigs. The seed FASTA of each is compared with one the script builds itself,
with `N` only at line-start markers, so a writer that also changed the `+` inside a seed line would
fail. A `\r` inside a source sequence line, at two offsets where a seed line would end and one where
it would not, gives the same two indexes and seed FASTA as the reference without it.

## A FASTA header with a blank after `>` broke `index --meth` (PR #1036) {#blank-led-fasta-header}

kseq ends a FASTA name at the first blank (any `isspace` character), so `> chr1 desc` and
`>\tchr1` parse as an empty name and the comment `chr1 desc`. `index` stored that empty name, as
bwa and bwa-mem2 do, and wrote the record to `.ann` as `0  chr1 desc`: plain `mem` only saw
`chr1` because the `.ann` reader skips blanks before the name. `index --meth` named its seed
contigs from the same empty name, so they were plain `r` and `f`: the index built with exit 0,
and every `mem --meth` then refused it ("inconsistent contig name"), with the advice to rebuild
it, which gave the same index. A header of blanks only (`>   `) was worse: its `.ann` line held
nothing but blanks, and loading the index failed for plain `mem` too.

`index` now takes the name of such a record from the comment's first word, and the annotation
from the rest less the one blank that ends the word, as kseq drops the one blank that ends a
name (`> chr1  desc` and `>chr1  desc` both keep ` desc`). The `--meth` seed writer names its
`r`/`f` contigs through the same helper (`bns_fasta_header`), so both indexes carry the same
name (`chr1`, `rchr1`, `fchr1`). A header with no word after its `>` (blanks only) is what a
bare `>` has always been: an empty name, which loads as `(null)` and whose seed contigs are `r`
and `f`, the pair the seed check already accepts. Headers with a name right after `>` are
handled as before.

What changes, by reference:

- **No blank right after any `>`:** nothing. For such a record the helper returns kseq's name
  and comment as they are, and `add1` stores them as `strdup` did, so every index file is
  byte-identical by construction (read from the code, not byte-compared against an older
  build). The one exception is malformed: a name that starts with a NUL byte was stored as an
  empty name and is now read as a blank-led header.
- **A blank-led header with a word:** every index file is now the one the same FASTA gives with
  the blanks after each `>` removed, with two exceptions. With CRLF line ends, a header that
  ends in exactly one blank after its name differs in `.ann`: kseq strips the `\r` only from a
  comment longer than one byte, so `>chr1 ` keeps the annotation `\r`, as before, while
  `> chr1 ` has none. And in malformed input, a NUL byte before or in the name cuts the whole
  blank-led header there, but only the name of the other.

  Only the `.ann` line differs from before: it loses the blank written for the empty name
  (`0  chr1 desc` becomes `0 chr1 desc`, `0  chr1  desc` becomes `0 chr1  desc`; `0  chr1`
  becomes `0 chr1 (null)`, as a header without a comment is written), and the blank that ends
  the name is written as a space, as for any header. The `.ann` reader skips the blanks before a
  name and drops the one blank after it, so the loaded name and annotation (the `XR:Z` tag of
  `-V`) are the same as before and plain `mem` output is unchanged by construction; `mem --meth`
  now runs. A `.meth` index built before this fix is still refused; rebuild it with `index --meth
  --force`.
- **A blanks-only header:** the index loads, with a contig named `(null)`, where before no
  index built from it could be loaded.

The change is in the index, so `mem --compat` on such an index sees it too: its `.ann` differs
from the one bwa and bwa-mem2 write for the same FASTA, while the loaded contig names and
annotations are the same (a blanks-only header gives an index neither of them can load).

Pinned by the blank-led header leg of `test/regression/meth_seed_index.sh`: two blank-led
contigs (one with two blanks between its name and comment), a tab-led one and a blanks-only
one, also with CRLF line ends and gzip. Every file of both indexes equals the one built from
the same FASTA with the blanks after `>` removed, the `.ann` names lines are checked as written,
plain `index` writes the same original index, plain `mem` and `mem --meth` place a read on each
contig by name, and `-V` keeps the annotation's leading blank. `test/unit/test_bns_fasta_header.cpp`
pins the helper, NUL bytes included.

## Seed extension accepted gap costs its vector kernels cannot hold (PR #989) {#extension-gap-costs}

Seed extension sends a pair to the 8-bit kernel when its lengths, seed score, band and z-drop fit
(`bsw8_envelope_ok`), else to the 16-bit kernel when its lengths and score fit, else to the scalar
one. Neither rule looked at the gap costs. The 8-bit kernels hold each gap's open plus extend in a
byte, so a sum of 256 became 0, a free gap open: at `-O 255 -E 1` or `-O 6 -E 250` a 150 bp read
with a one-base deletion came out `53M1D97M`, where bwa reports `53S97M` and a supplementary
`55M95H`. The 128-bit 16-bit kernel opens a gap by subtracting open plus extend, with wraparound,
from a diagonal score that can be slightly negative (`1 - B` past a mismatch, or a negative `--meth`
seed score), so at `-O 32765 -E 1` (default `-B 4`) the gap opened near 32767 and records came out
with `AS:i:32767` and indels bwa does not report; above 32767 the constant itself wraps
(`-O 40000`). That kernel is built for NEON and for the x86 SSE4.1, SSE4.2 and AVX tiers, but `mem`
refuses an x86 tier below AVX2, so in practice it runs on arm64 only. The AVX2 and AVX-512BW 16-bit
kernels floor the diagonal at 0 and open gaps with a saturating subtraction, so they do not show the
`-O 32765` case, but their gap extends and their first row and column still use signed 16-bit
arithmetic, which goes wrong once a cost passes 32767 (`-O 40000`, `-O 6 -E 40000`).

The 8-bit gate now also requires `o + e <= 255` on both gaps (the bound mate rescue applies,
`kswv_gap_costs_fit`), and the 16-bit tier `min(h0, 1) + INT8_MIN - (o + e) >= INT16_MIN` on both,
the lowest diagonal score a gap opens from minus its cost (`o + e <= 32641` for a positive seed
score, less for the negative seeds of `--meth`); a pair that fails goes to the next tier, the
scalar kernel last. That kernel has no lane width to overflow: it computes in `int` exactly as
bwa's `ksw_extend2` does, so it is exact while a gap's cost over the pair's length fits an `int`,
and past that (an `-E` near 2^31 divided by the pair's length) it overflows as bwa does. The bound
is taken from the 128-bit kernel and applied on every SIMD tier: it is below 32768, so it also
keeps the AVX2 and AVX-512BW kernels' costs in range, and routing does not depend on the tier.
First proposed in [#958](https://github.com/fg-labs/bwa-mem3/pull/958).

Routing changes only at those costs, and for `--meth` seed scores below the 16-bit bound. That
bound is `o + e <= min(h0, 1) + 32640`, so with `o + e <= 255` (the defaults included) a pair keeps
its tier whenever its seed score `h0` is at least `o + e - 32640`. Every non-negative seed score
does, so output without `--meth`, and every pair with a non-negative seed score under it, is
byte-identical by construction at those costs. Under `--meth` a seed score can be negative, and
one below `o + e - 32640` (below -32385 at any such cost) used to pass the 16-bit gate whenever
`minval` was non-negative and now takes the scalar kernel, the reference the vector kernels are
tested against; such a pair's output changes only where the 16-bit kernel's result differed from
it. Clamping `h0` instead would keep those pairs on the 16-bit tier but turn the seed's diagonal
into a local restart, which changes the alignment itself, so the bound is applied as is.

Measured on an Apple M1 Max (arm64, NEON tier, Apple clang 21) with 80 simulated reads of
340-2,000 bp (about 1% substitutions and up to three 1-3 bp indels each) from a 3 kb slice of
GRCh38 chr20, compared with bwa 0.7.19 on columns 1-6,
`NM`, `MD` and `AS`: at `-O 255 -E 1`, `-O 6 -E 250`, `-O 32765 -E 1`, `-O 32766 -E 1`,
`-O 40000 -E 1` and `-O 6 -E 32000` every one of bwa's 194 records is now matched, where before
19, 17, 17, 33, 190 and 11 were not; at `-O 254 -E 1` and the defaults both builds match it on
every record. The `-O 32765` and `-O 32766` differences before the fix come from the 128-bit
16-bit kernel (21 and 39 records differ with the 8-bit tier off), so they are arm64-only: the AVX2
and AVX-512BW kernels floor the diagonal at 0. Pinned
by `test/regression/mem_extend_cli.sh` (a read with a 2-base deletion at `-O 255 -E 1` splits into
two records, as in bwa; a 41-base seed followed by 300 mismatches stays `41M300S` at
`-O 32766 -E 1`), `test/unit/test_ext_tier_partition.cpp` (each bound from both sides, on either
gap, with a positive and a negative seed score) and `test/unit/test_bandedswa_gap_bound.cpp` (the
kernels against the scalar one: `getScores16` at the 16-bit bound with the cost in the open or the
extend, and on arm64 one past it, where it differs; `getScores8` at `o + e == 255`).

## `-R` with an empty `ID:` is refused (PR #1003) {#rg-empty-id}

`-R '@RG\tID:\tSM:x'` was accepted: the header carried `@RG ID: SM:x`, no record carried
`RG:Z`, and the run exited 0, so a tool that needs a read group on every record failed later in
the pipeline instead of at the command line. bwa 0.7.19 and bwa-mem2 v2.2.1 do the same.
`bwa_rg_parse` (`src/bwa.cpp`) now refuses an ID that ends where it starts (at a TAB, a newline or
the end of the line) through the same path as a missing `ID:`: it returns NULL with the reason,
`mem_opt_set_rg` (`src/bwamem.cpp`) prints
`[E::bwa_set_rg] empty ID at the read group line -- give -R a non-empty ID, e.g. '@RG\tID:sample1'`,
and `mem` exits 1 before writing anything. This holds under `--compat` too, where both targets run
the same command line. Only the first `ID:` is checked, the one that becomes `RG:Z`; a later `@RG`
line in the same value (after a `\n`) is written to the header as given, as before.

Every other `-R` line that was accepted before is still accepted, and its output is
byte-identical by construction: the change only adds a refusal ahead of the ID copy. Pinned by
`test/unit/test_mem_io_header.cpp` (a one-character ID accepted; a later `@RG` line with an empty
`ID:` accepted and written as given; the ID empty before an escaped `\t`, at the end of the line
and before a newline, each refused with the full message) and
`test/regression/mem_io_cli.sh` (exit 1, the message, and an empty output, by default and under
`--compat=bwa-mem` and `--compat=bwa-mem2`).

## `--chimera-qc` capped a record's `MAPQ` but not its mate's `MQ:i` or its `SA:Z` entry (PR #993)

`--chimera-qc` caps `MAPQ` at 1 when a record's longest aligned run covers less than 44 % of the
read. The cap was applied to the writer's local copy of the record, so the two fields that repeat
that `MAPQ` on other records kept the uncapped value: read 1 written `MAPQ 1 60M90S` had a read 2
with `MQ:i:60`, and a capped split hit `MAPQ 1 61M89H` (a secondary, `0x100`: `--meth` implies
`-M`) was listed as `...,60,0` in its primary's `SA:Z`. One helper now holds the rule, and the
mate's `MQ:i` (the mate's read length taken from its CIGAR, insertions and clips counted,
deletions not) and each `SA:Z` entry apply it as the record itself does: a `MAPQ` above 1 is
repeated as 1, and a `MAPQ` of 0 or 1 is repeated unchanged.

`--meth --chimera-qc` only, and only `MQ:i` and the `MAPQ` field of `SA:Z` entries change, on the
records whose mate or other alignment is capped. Without `--chimera-qc` the output is
byte-identical by construction. Measured on an Apple M1 Max (arm64, NEON tier, Apple clang), on
3,000 simulated paired bisulfite reads with chimeric and split reads the code before this change
wrote 674 of 7,446 `MQ:i` and 951 of 2,892 `SA:Z` entries that disagree with the record they name,
and on the 46k 100 bp pairs of the bwa-meth example 818 of 92,864 `MQ:i` and 17 of 276 `SA:Z`
entries; this change writes none, and with those two fields masked nothing else differs (SAM and
`--bam`). Other hosts and tiers were not measured; the cap itself is scalar writer code applied
after alignment. Pinned by `test/regression/mem_meth_mapq.sh` (the chimera-qc block: under both
`--meth-mapq` modes, a pair and a split read whose capped record is repeated as 1, mates with an
insertion and a deletion near the 44 % boundary, a capped `MAPQ` of 0 repeated as 0, and the same
inputs without `--chimera-qc` left uncapped), which fails without the fix.

## Last `.alt` name with no final newline (PR #1009) {#alt-last-name-eof}

The index loader reads each `.alt` name up to the first tab or line end and looked it up only
there, so the name on a last line with no final newline was dropped. In a `.alt` of bare names
that contig then stayed primary: with a primary contig, a 20 kb ALT copy of part of it and 100
reads drawn from that region, `prim_alt\n` gave 100 of 100 reads at MAPQ >= 30 and `AH:*` on the
`@SQ` line, while `prim_alt` with no newline gave 0 of 100 and no `AH:*`, with no warning. bwa
0.7.19 and bwa-mem2 v2.2.1 drop the name too.
End of file now ends a pending name as a newline does, in every mode, both `--compat` targets
included, so neither target is byte-identical to its upstream on such a file. A whole SAM-format
`.alt` such as GRCh38's ends every name at a tab and is read as before. A SAM `.alt` cut off inside
the QNAME of its first record has no line that marks it as SAM records, so it is read as bare names
and its last line can flag a contig the old reader left primary.

Two guards keep a damaged file from flagging the wrong contig. If an earlier line other than a
header line has a tab, the file holds SAM records, and a last line with no tab and no final newline
is a record cut off inside its QNAME: its prefix could name a primary chromosome, so it flags
nothing and the loader prints a `[W::bns_restore]` warning naming the file. A read error stops the
load with an error instead of looking up the partial name, as the `--alt-project` lift loader
already does. `--alt-project` itself is unaffected: a `.alt` with no SAM record has no line it can
lift, so it refuses that file before and after. Pinned by `test/unit/test_bns_restore_corrupt.cpp`
(bare names, header lines and the longest and overlong names at end of file, a truncated SAM
`.alt` whose cut-off prefix names a primary contig, and a `.alt` that cannot be read) and
`test/regression/alt_pa_parity.sh` (the bare-name file against the full record, by default and
under both `--compat` targets, and a truncated SAM `.alt`).

## Whitespace inside FASTA sequence lines is dropped at index time ([#1005](https://github.com/fg-labs/bwa-mem3/pull/1005)) {#fasta-whitespace}

Upstream `add1` (bwa-mem2, and bwa 0.7.19) packs every byte of a sequence line that is not an
upper- or lower-case `A`/`C`/`G`/`T` as part of a hole, one hole per run of the same byte, and
records the byte itself in `.amb`. A space or tab inside a sequence line, or the lone `\r` that a
blank line of a CRLF file leaves behind, therefore became a hole (a 5000-base contig indexed as
5001) whose `.amb` line the reader cannot parse, since it reads the hole character as a
whitespace-delimited word. `index` exited 0, and every `mem` on that index exited 1 with `Parse
error reading <prefix>.amb`.

bwa-mem3 drops every `isspace` byte from a sequence before packing it. The `--meth` preflight
counts bases the same way, and the `--meth` seed FASTA (kept as `<prefix>.meth.fa` by
`--keep-meth-fasta`) carries the same bases, wrapped at 100 a line. Contig lengths and coordinates
are counts of the remaining bytes, so the index equals that of the same FASTA written without the
whitespace (unless removing it would put a stray `>`, `@` or `+` at the start of a line, where it
is read as a record marker). A record whose sequence lines hold only whitespace has no bases, like
a record with no sequence lines, and `index` refuses either before any existing output is touched
([#1000](https://github.com/fg-labs/bwa-mem3/pull/1000)). FASTA with no such bytes indexes
byte-identically to before, with one exception: a NUL byte that starts a sequence is now a hole of
its own, where upstream records none there and lengthens the last earlier hole instead. Other tools
may not read such a file the same way: `samtools faidx` (1.25) refuses most of them (`Different
line length`), and on a one-line sequence with a space it reports the same length but fetches
regions by byte, shifted past the space. Strip the whitespace before sharing the FASTA.

An index built from such a FASTA by upstream or by an earlier bwa-mem3 still fails to load; the
`.amb` parse error now names the repair, rebuilding it with `bwa-mem3 index --force` (with `--meth`
for a `--meth` index, whose seed index has an `.amb` of its own). Pinned by
`test/regression/index_fasta_whitespace.sh` (a plain and a `--meth` index, and the kept seed FASTA,
byte-identical to those of the whitespace-free FASTA; the repair message),
`test/regression/index_overwrite.sh` (a whitespace-only reference refused with every existing
output unchanged, plain, `--meth` and `--meth --meth-only`) and the unit tests
`test/unit/test_bns_seq_strip_space.cpp` and `test/unit/test_bns_restore_corrupt.cpp`. The
stray-`\r` leg of `test/regression/meth_seed_index.sh` covers a `\r` in the middle of a line.

## A `-C` comment tag that the aligner also writes appeared twice (PR #1004)

`-C` copies the FASTQ comment after the aligner's own tags. A comment carrying a tag the aligner
also writes gave that tag twice: a read whose comment is `NM:i:5` came out with
`NM:i:0 ... NM:i:5`, in SAM text, in `--bam` and in `--meth` (which turns `-C` on). SAM allows
each tag once, and a reader that keeps the last value gets the stale one; re-aligned reads that
carry their old `NM`, `MD` or `AS` in the comment hit this. bwa 0.7.19 appends the duplicate the
same way.

Both writers now leave out a comment tag that the aligner also writes on the same record
(`mem_aln2sam` for SAM text, `append_sam_aux_tokens` for `--bam` and `--meth`), so the aligner's
value is the one that stays. This includes the `XR:Z` that `-V` writes after the comment, and it is
decided for each record: an unmapped read has no `NM` of its own and keeps the comment's. The other
tokens are copied as before, in the same order, a tag the comment itself repeats included, so by
construction the output changes only for a comment that repeats one of the aligner's tags. This
applies under both `--compat` targets too.

Pinned by `test/unit/test_mem_io_sam_record.cpp` (whole records from both writers) and by the `-C`
legs of `test/regression/mem_io_cli.sh` (SAM text, `--bam`, `--meth` and both `--compat` targets).

## `-C` integer tags of 2^31 and above wrapped in `--bam` and `--meth` (PR #1018)

`-C` copies FASTQ comment tokens into each record. The SAM text path appends the comment verbatim,
but `--bam` and `--meth` (both containers) parse each token into a BAM tag, and an `i` value was cast
to `int32_t`. BAM can hold -2^31..2^32-1, but a comment `XI:i:3000000000` came out as
`XI:i:-1294967296`, `4294967295` as `-1` and `2147483648` as `-2147483648`.

A value in -2^31..2^31-1 is still stored as a 4-byte `i`, so those records are byte-identical. A
value in 2^31..2^32-1 is now stored as `I` (uint32), as htslib stores it, and reads back unchanged;
a value outside that range is skipped (plain SAM text still carries it verbatim). Plain SAM text
output is unchanged, so `--compat` SAM text is byte-identical, and `--compat --bam` gets the same
fix. bwa 0.7.19 has no BAM writer and appends the comment as text, like the SAM path.

Pinned by `aux: -C integer tags keep their value across the whole BAM range` in
`test/unit/test_bam_aux_append_propagation.cpp`.

## Upstream port divergences: all chains dropped by the weight filter (PR #489) and the SA sentinel offset (PR #469)

bwa-mem2 advertises output identical to bwa. Two records are known where its port is not
faithful, and on both the default path follows bwa; `--compat=bwa-mem2` reproduces bwa-mem2 as
shipped, because parity with that release is its contract (see
[Equivalence → Byte-identical output](equivalence.md#byte-identical-output---compat)).

- **All chains dropped by the weight filter** ([#310](https://github.com/fg-labs/bwa-mem3/issues/310),
  default fixed in [#489](https://github.com/fg-labs/bwa-mem3/pull/489)). With `-W` above zero or
  an `-x pacbio`/`pbref`/`ont2d` preset, when the weight filter drops every chain for a read, bwa
  reports zero survivors and the read goes out unmapped. bwa-mem2's seqid-range bookkeeping
  rebuilds a count of one for the emptied array and extends the chain the filter just rejected —
  whose seeds it has already freed, so what it extends depends on the allocator. Unreachable at
  default settings, since `min_chain_weight` defaults to 0. Pinned by
  `test/regression/chain_flt_empty_compat.sh`.
- **Suffix-array sentinel offset** ([#469](https://github.com/fg-labs/bwa-mem3/pull/469)).
  bwa-mem2's software-pipelined SA lookup drops the accumulated LF-walk offset when the walk
  reaches the sentinel row, placing a hit within the first few bases of the concatenated reference
  up to a few bases too far left; bwa's `bwt_sa` counts the walk. Latent on hg38 (which opens with
  a long `N` run), reachable on small or custom references. Pinned by
  `test/sa_lookup_sentinel_parity_test.cpp` and `test/regression/compat_sa_sentinel.sh`.

## Changes catalog

| Item | bwa-mem3 PR | Upstream PR/issue | Status |
|------|-------------|-------------------|--------|
| `@PG CL:` tab escape | [#54](https://github.com/fg-labs/bwa-mem3/pull/54) | [bwa-mem2#293](https://github.com/bwa-mem2/bwa-mem2/issues/293) | fork-only (open upstream issue) |
| SMEM buffer overflow on >151 bp reads | [#55](https://github.com/fg-labs/bwa-mem3/pull/55) | [bwa-mem2#238](https://github.com/bwa-mem2/bwa-mem2/pull/238), [bwa-mem2#210](https://github.com/bwa-mem2/bwa-mem2/issues/210) | fork-only (upstream PR closed unmerged) |
| kswv nrow==0 guard | [#51](https://github.com/fg-labs/bwa-mem3/pull/51) | [bwa-mem2#289](https://github.com/bwa-mem2/bwa-mem2/pull/289) | fork-only (upstream PR open) |
| AVX-512BW dispatch guard | [#26](https://github.com/fg-labs/bwa-mem3/pull/26) | — | fork-only |
| AVX2 score2 plateau disable (superseded) | [#27](https://github.com/fg-labs/bwa-mem3/issues/27) | — | closed (superseded by #28) |
| AVX2 score2 plateau fix | [#28](https://github.com/fg-labs/bwa-mem3/pull/28) | — | fork-only |
| NEON + AVX-512BW 8-bit score2 fix | [#29](https://github.com/fg-labs/bwa-mem3/pull/29) | — | fork-only |
| AVX-512BW 16-bit score2 fix | [#30](https://github.com/fg-labs/bwa-mem3/pull/30) | — | fork-only |
| NEON 16-bit kernel rewrite | [#31](https://github.com/fg-labs/bwa-mem3/pull/31) | — | fork-only |
| 8-bit banded-SW envelope cap at `w = 124` | [#422](https://github.com/fg-labs/bwa-mem3/pull/422) | — | fork-only (only affects `-w >= 125`; default `-w 100` byte-identical) |
| Vector banded-SW z-drop gate at `-d 0` | [#424](https://github.com/fg-labs/bwa-mem3/pull/424) | — | fork-only (z-drop-disabled only; default `-d 100` byte-identical) |
| 16-bit banded-SW per-lane band clamp (wide arithmetic) | [#423](https://github.com/fg-labs/bwa-mem3/pull/423) | — | fork-only (non-default scoring only; default path unchanged — see the correctness note above) |
| `--meth` SEQ restore clamps unsupported bytes to `N` | [#463](https://github.com/fg-labs/bwa-mem3/pull/463) | — | fork-only (`--meth` only; changes a `-` byte to `N` on the `nst_nt4_table` lookup paths only — the direct-copy forward path of that time (replaced in #994), all other bytes, and the default path are unchanged) |
| `--meth` forward-strand `SEQ` kept IUPAC letters | [#994](https://github.com/fg-labs/bwa-mem3/pull/994) | — | fork-only (`--meth` only; the `SEQ` of a forward-strand record (including a `-M` split part flagged `0x100`) or an unmapped record not placed at a reverse-strand mate, whose read has an IUPAC letter, `=` or a digit `0`-`3` now has `N` there, as reverse-strand records and plain `mem` do; reads without such bytes byte-identical by construction) |
| Symmetric ref/query length bounds guards on the SW wrappers | [#467](https://github.com/fg-labs/bwa-mem3/pull/467) | — | fork-only (invalid-input contract; valid-input records byte-identical by construction — see the PR #467 correctness note above for the measured scope) |
| Banded-SW `qlen` band-clamp reach slot overflow (`int32_t` reach) | [#468](https://github.com/fg-labs/bwa-mem3/pull/468) | — | fork-only (8-bit widening defensive; 16-bit divergence only at non-default `-A >= 3` long-query, `len2 * A > 65535` — default alignment records unchanged for fixed batch composition, see the correctness note above) |
| Extension staging copied a chain's windows once per seed | [#524](https://github.com/fg-labs/bwa-mem3/pull/524) | — | fork-only (inputs that aborted because a repeat chain staged its window once per seed now complete; the `int32` staging limit itself is unchanged; records of inputs that already ran byte-identical by construction — see the PR #524 correctness note above for the measured scope) |
| 8-bit banded-SW score for a negative seed score depended on its SIMD group | [#528](https://github.com/fg-labs/bwa-mem3/pull/528) | — | fork-only (`--meth` only; records whose extension had a negative seed score can change and are now independent of batching; non-`--meth` output byte-identical by construction — see the PR #528 correctness note above) |
| Extension retry ladder stopped early on the ungapped band bound | [#540](https://github.com/fg-labs/bwa-mem3/pull/540) | — | fork-only (a record can change only where the early stop diverged from the full ladder, by recording a narrower band or different extension end fields; none changed on the WGS or SBX sets measured — see the correctness note above) |
| Extension retry ladder ran four rungs where upstream runs two | [#543](https://github.com/fg-labs/bwa-mem3/pull/543) | — | fork-only (only an extension of more than 156 query bases at the default `-w 100` and scoring can reach a third rung, so under those defaults 150 bp reads are unchanged by construction; a narrower `-w` lowers the bound (`a*L > o_min + e_min*3w/2`, more than 36 query bases at `-w 20`); longer reads can change CIGAR, `AS` and the recorded band where the stop test failed at `2w` — see the correctness note above) |
| Ungapped fast path: record tie-break and z-drop guard | [#544](https://github.com/fg-labs/bwa-mem3/pull/544) | — | fork-only (non-default parameters only: `-L 0`, gap costs that admit a second mismatch after a tie, `-d` below `b * x_threshold`, or `-w` below 2; the default `-L 5 -d 100` is byte-identical — see the correctness note above) |
| `--meth` mate rescued off a reverse-strand anchor took the other strand | [#553](https://github.com/fg-labs/bwa-mem3/pull/553) | — | fork-only (`--meth` paired-end only, every chemistry; a mate rescued in a window on the reverse half gets its own `XG`/`XM` and a CIGAR/`NM` that no longer count its conversions (`MD` follows the CIGAR), where an indel can move and shift `POS`; its locus, `AS` and `XS` are unchanged, as is `MAPQ` unless `--chimera-qc` caps it on the regenerated CIGAR, its anchor changes only in `MC`/`PNEXT`/`TLEN`, a rescued alt hit in `XA:Z` can change, and `--set-as-failed`/`--chimera-qc` can flip the pair's `0x200`/`0x2`; every other record is byte-identical by construction — see the correctness note above) |
| Banded-SW extension results depended on their SIMD lane group | [#565](https://github.com/fg-labs/bwa-mem3/pull/565) | — | fork-only, also under `--compat` (bwa-mem2 v2.2.1 has the same coupling; reachable only on highly divergent pairs, and no record changed on the WGS and WES sets measured — see the correctness note above) |
| 8-bit banded-SW z-drop gates at huge gap extends | [#579](https://github.com/fg-labs/bwa-mem3/pull/579) | — | fork-only (`-E` above 493447 only, where Apple silicon and the AVX2 / AVX-512BW tiers could report a longer extension than the other kernels; default output byte-identical by construction — see the correctness note above) |
| x86 `kswv` scored a `-` query base by its SIMD lane group | [#636](https://github.com/fg-labs/bwa-mem3/pull/636) | — | fork-only, also under `--compat` (x86 only, forward-oriented rescued mates containing `-`; now scored as on NEON and independent of batching; every other input's `kswv` results byte-identical by construction) |
| kseq2bseq1 zero-initialization | [#22](https://github.com/fg-labs/bwa-mem3/pull/22) | — | fork-only |
| `--legacy-reader` cut a read at its first NUL byte | [#1019](https://github.com/fg-labs/bwa-mem3/pull/1019) | — | fork-only, also under `--compat` (`--legacy-reader` input with a NUL byte in a read's sequence only; the read is kept whole as by the default reader and bwa 0.7.19, while bwa-mem2 v2.2.1 cuts it at the NUL; in paired-end input its mate's record changes with it, and other reads can change through the legacy reader's batch boundaries or the insert-size estimate (not with `-I`); input with no NUL byte byte-identical by construction) |
| Proper-pair flag from emitted alignment | [#17](https://github.com/fg-labs/bwa-mem3/pull/17) | — | fork-only, **opt-in** (`--proper-pair-from-emitted`; default matches both upstreams, [#362](https://github.com/fg-labs/bwa-mem3/issues/362)) |
| All chains dropped by the weight filter: default follows bwa | [#489](https://github.com/fg-labs/bwa-mem3/pull/489) | — ([#310](https://github.com/fg-labs/bwa-mem3/issues/310)) | fork-only; `--compat=bwa-mem2` reproduces bwa-mem2 |
| Suffix-array sentinel offset in the prefetch lookup | [#469](https://github.com/fg-labs/bwa-mem3/pull/469) | — | fork-only; `--compat=bwa-mem2` reproduces bwa-mem2 |
| A read base `-` is scored as `N` | [#639](https://github.com/fg-labs/bwa-mem3/pull/639) | — | fork-only, also under `--compat` (reads containing `-` only; upstream scores it by an out-of-row matrix read and prints a NUL in SEQ; input with no `-` byte-identical by construction; other pairs in a batch with `-` reads can change only through the insert-size estimate) |
| `--meth` pair with a negative-score end on aarch64 | [#659](https://github.com/fg-labs/bwa-mem3/pull/659) | — | fork-only (`--meth` paired-end on aarch64 only, where a read with a negative-score end paired at `MAPQ` 191/209 with no `AS`; it now scores as x86 builds did; x86 and non-`--meth` output byte-identical by construction — see the correctness note above) |
| `--meth` seed prune lost the primary-assembly hit of a read from an ALT copy | [#1023](https://github.com/fg-labs/bwa-mem3/pull/1023) | — | fork-only (reported in [#908](https://github.com/fg-labs/bwa-mem3/issues/908), first addressed in [#962](https://github.com/fg-labs/bwa-mem3/pull/962); `--meth` with a seed prune on an index with a `.alt` only: a read left with a live ALT hit is realigned without the prune, with its mate, and with `-I` pinned each template then equals the pruned alignment or `--meth-seed-prune=off`'s; without `-I`, other pairs in a batch with a realigned template can change through the insert-size estimate, and where an automatic `--extend-mate-concordant` window caps chains (as under `--fast`) so can the next batch's records; `BWAMEM3_METH_PRUNE_ALT_REALIGN=off` restores the bare prune; without a `.alt`, byte-identical by construction) |
| Short-window mate rescue accepted unsafe gap costs | [#897](https://github.com/fg-labs/bwa-mem3/pull/897) | — | fork-only, also under `--compat`; unsafe selected-width gap costs now use the scalar reference on short windows too; default and safe-cost routing unchanged |
| Scalar local SW missed stripe-crossing insertions at `-O x,0` | [#886](https://github.com/fg-labs/bwa-mem3/pull/886) | — | fork-only, also under `--compat` (an insertion gap open of 0 when insertion gap costs fit the kernel's unsigned lane; `--meth` scalar mate rescue, the conversion-blind reprice, and the short-seed screen, at the default `-W` only on reads over 724 bp; positive insertion opens are byte-identical by construction when `o_ins + e_ins` is below 256 on the 8-bit kernel or 65536 on the 16-bit one; larger costs wrap, and their output can change too; at `-O x,0` mate rescue on every path, kswv included, differs from bwa and from bwa-mem2 below AVX-512BW, under `--compat` too: [#987](https://github.com/fg-labs/bwa-mem3/pull/987)) |
| `-B 128` mismatch scored 0 by the 128-bit 8-bit extension kernel | [#986](https://github.com/fg-labs/bwa-mem3/pull/986) | — | fork-only, also under `--compat` (arm64 at an effective `-B 128` only: a mismatch now costs 128, as on x86 and in bwa; `-B 127` and below byte-identical by construction) |
| An empty read was written with an empty SEQ column | [#1008](https://github.com/fg-labs/bwa-mem3/pull/1008) | — | fork-only, also under `--compat` (zero-length reads only: SEQ is now `*`, as `--bam` already wrote, where bwa and bwa-mem2 write an empty column that htsjdk rejects; every read with bases byte-identical) |
| A non-`@` line of the `.hdr`/`.dict` sidecar was copied into the header | [#1011](https://github.com/fg-labs/bwa-mem3/pull/1011) | — | fork-only, not under `--compat` (which ignores the sidecar); only a sidecar with a line that does not start with `@`, or that starts with a UTF-8 byte-order mark, changes; an all-`@` sidecar, and every run without one, byte-identical |
| `-p` split a pair at a batch boundary after an unpaired read | [#971](https://github.com/fg-labs/bwa-mem3/pull/971) | [bwa#403](https://github.com/lh3/bwa/issues/403) | fork-only, also under `--compat` (`-p` input with both pairs and unpaired reads only; interleaved input with only pairs, `-p` input with no pair, and every run without `-p`, byte-identical) |
| Default tie-breaks on mixed `-p` input depended on the batch size | [#1058](https://github.com/fg-labs/bwa-mem3/pull/1058) | — | fork-only, not under `--compat` (`-p` input with both pairs and unpaired reads only, and there only reads or pairs with equal-score choices; every other input byte-identical) |
| A stray `>`, `@` or `+` at a `--meth` seed line start broke the seed index | [#1035](https://github.com/fg-labs/bwa-mem3/pull/1035) | — | fork-only (`index --meth` only; a reference with one of these inside a sequence line at an offset that is a multiple of 100, which gave a seed index `mem --meth` refused or failed to build, now gets `N` there in the seed; every seed index `mem --meth` loaded before, the original-alphabet index and plain `mem` byte-identical by construction) |
| A FASTA header with a blank after `>` broke `index --meth` | [#1036](https://github.com/fg-labs/bwa-mem3/pull/1036) | — | fork-only, also under `--compat` (`index` of a reference with a header like `> chr1 desc` only: the `.ann` line loses a blank and the loaded name and annotation are unchanged, `mem --meth` now accepts the index, a blanks-only header now loads as `(null)`; every other reference's index byte-identical by construction, malformed names starting with a NUL byte aside) |
| Seed extension accepted gap costs the vector kernels cannot hold | [#989](https://github.com/fg-labs/bwa-mem3/pull/989) | — | fork-only, also under `--compat` (only where a gap's `o + e` exceeds 255, or `min(h0, 1) + 32640` for the 16-bit tier: those pairs now take the next tier, the scalar kernel last; at `o + e <= 255`, the defaults included, every pair with a seed score `h0 >= o + e - 32640` keeps its routing and output, which covers all output without `--meth`; a `--meth` seed score below that now takes the scalar kernel) |
| `-R` with an empty `ID:` refused | [#1003](https://github.com/fg-labs/bwa-mem3/pull/1003) | — | fork-only, also under `--compat` (bwa 0.7.19 and bwa-mem2 v2.2.1 accept it, exit 0 and write no `RG:Z`; every other `-R` line accepted before is unchanged) |
| `--chimera-qc` capped a record's `MAPQ` but not its mate's `MQ:i` or its `SA:Z` entry | [#993](https://github.com/fg-labs/bwa-mem3/pull/993) | — | fork-only (`--meth --chimera-qc` only; `MQ:i` and the `SA:Z` entry `MAPQ` now repeat the capped `MAPQ` of the record they name; without `--chimera-qc` byte-identical by construction) |
| The `@HD` of a `.dict` sidecar replaced `SO:unsorted GO:query` | [#1043](https://github.com/fg-labs/bwa-mem3/pull/1043) | — | fork-only, not under `--compat` (which ignores the sidecar); only the `@HD` line changes, and only with a `.dict` that has an `@HD`, no `.hdr` and no `-H` `@HD`, or on an index that `index --meth -p` relocated from such a reference; `mem --meth` and every other run byte-identical |
| Last `.alt` name with no final newline | [#1009](https://github.com/fg-labs/bwa-mem3/pull/1009) | — | fork-only, also under `--compat` (a `.alt` of bare names with no final newline only: its last name is now flagged ALT; a whole SAM `.alt` is read as before, one cut off inside a later QNAME flags nothing for that line and warns, and one cut off inside its first QNAME is read as bare names) |
| Whitespace inside FASTA sequence lines dropped at index time | [#1005](https://github.com/fg-labs/bwa-mem3/pull/1005) | — | fork-only (index construction; a FASTA with a space, tab or `\r` inside its sequence (a blank CRLF line leaves one) now gives an index that loads, with lengths that count bases only, where upstream's index failed every `mem`; FASTA without such bytes indexes byte-identically, except that a NUL byte that starts a sequence is now a hole of its own) |
| A `-C` comment tag that the aligner also writes appeared twice | [#1004](https://github.com/fg-labs/bwa-mem3/pull/1004) | — | fork-only, also under `--compat` (only `-C` and `--meth` runs whose comment repeats a tag the aligner writes on that record, `-V`'s `XR:Z` included: the comment's copy is left out; everything else byte-identical by construction) |
| `-C` integer tags of 2^31 and above wrapped in `--bam` and `--meth` | [#1018](https://github.com/fg-labs/bwa-mem3/pull/1018) | — | fork-only, also under `--compat --bam` (`--bam` and `--meth` output of `-C` comment tags with an `i` value of 2^31 or more, now `I`, or outside -2^31..2^32-1, now skipped; values in int32 range and plain SAM text output byte-identical) |

---

**See also:**
[Performance improvements](performance.md) ·
[Architecture support](arch-support.md) ·
[Fork changes vs. upstream](../reference/pr-catalog.md) ·
[Developer Guide → Regression test framework](../developer-guide/regression-tests.md) ·
[Performance → SIMD dispatch matrix](../performance/simd-dispatch.md)
