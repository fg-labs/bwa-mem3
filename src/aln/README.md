# src/aln: bwa `aln`/`samse`/`sampe` port

This directory holds the code behind `bwa-mem3 aln`, a fused port of bwa's
short-read `aln` + `samse`/`sampe` pipeline whose SAM records without `--meth`,
`--short-insert`, `--ref-span-insert`, `--known-snvs` or `--exact-rescue-window` are byte-identical to
stock bwa 0.7.19's (the header is too, except the `@PG` line, which names bwa-mem3), as
checked on the generated reads described in `docs/src/cli/aln.md`.

## Provenance

| Item | Value |
| --- | --- |
| Upstream repository | https://github.com/lh3/bwa |
| Branch | `Apache2` |
| Commit | `a08c7c0` (a08c7c05517ab534b1618514507e95cfeaf8cdc7) |
| License | Apache License 2.0 (`LICENSE` in this directory); relicensing statement at https://github.com/lh3/bwa/issues/389 |

Code is copied only from the `Apache2` branch, never from `master` or a release
tag. Upstream's `bwt.c` (in `aln_bwt.*`) and `bntseq.c` (in `bwase.cpp`) carry an MIT
notice, and those files keep it verbatim. Upstream's `bwtaln.c`, `bwtgap.c`, `bwase.c`,
`bwape.c` and `bwaseqio.c` carry no copyright block; the "Heng Li and the bwa
contributors" line in the headers of the files derived from them was added here.

## Files

| File | Origin |
| --- | --- |
| `bwtgap.h`, `bwtgap.cpp` | `bwtgap.h`/`bwtgap.c`: the backtracking search (`bwt_match_gap` and its priority stack), plus the chunked stack `gap_cstack_t`/`gap_pool_t`, `width_walk_init`/`width_walk_run` and `gap_slots_run` (new). The interleaved search (the job functions, the stack helpers, `gap_slots_run`) is a template over a policy: `AlnStock` is the stock search; `bash test/tools/disasm_identity.sh BASE NEW` compares its instructions against the pre-template build (a manual pre-release check; CI runs only its negative controls, `test/tools/disasm_identity_test.sh`); the batch driver's group loop, thread fan-out and duplicate compaction take the same policy (`gap_group<P>` in `bwtaln.cpp`); `AlnMeth` is `aln --meth`. Both policies use stock-sized entries: 511 per chunk; typed capacity derives from the actual stock chunk allocation |
| `bwtaln.cpp` | the search half of `bwtaln.c`: `gap_init_opt`, `bwa_cal_maxdiff`, `bwt_cal_width`, `bwa_cal_sa_reg_gap` and the thread fan-out |
| `bwase.h`, `bwase.cpp` | `bwase.h`/`bwase.c`: the SAM half of samse (`bwa_aln2seq_core`, `bwa_sa2pos`, `bwa_cal_pac_pos_core`, `bwa_refine_gapped`, `bwa_print_sam1`), plus `bns_cnt_ambi` from `bntseq.c`; `bwa_pos_from_sa` (new) is `bwa_sa2pos`'s tail, split out |
| `bwape.h`, `bwape.cpp` | `bwape.c`: the pairing half of sampe (`bwa_init_pe_opt`, `infer_isize`, `pairing`, `bwa_cal_pac_pos_pe`, `bwa_sw_core`, and `bwa_paired_sw`'s body as `bwa_paired_sw_core`/`bwa_paired_sw_report`) |
| `aln_out.h`, `aln_out.cpp`, `aln_main.h`, `aln_main.cpp` | new code (MIT, as the rest of bwa-mem3; `SPDX-License-Identifier` line): the SAM/BAM sink and the `aln` subcommand driver (`bwa_aln` and `bwa_sai2sam_se` option handling, fused) |
| `aln_meth.h`, `aln_meth.cpp`, `aln_meth_search.h`, `aln_meth_realign.h`, `aln_meth_realign.cpp` | new code (MIT): converted candidate-window discovery, owned fixed-reward global CIGARs, stock chemistry-aware cost/count accounting, and methylation single/paired output. See the ranking and resource limits below |
| `aln_known_snvs.h`, `aln_known_snvs.cpp` | new code (MIT): sites-only VCF/BCF loading, single-allele ALT-window discovery, per-locus hit merging, ALT-aware refinement, site votes and twin annotations |
| `aln_meth_prove.h`, `aln_meth_prove.cpp` | new code (MIT): exact refutations for the `--meth` search: lower bounds on the unit edit distance between the converted read and the converted index text at a locus, which prove that no search path reaches a hit there, and the pigeonhole no-hit proof built on them, which the search tries only under the stock cuts (from `aln_meth_boundary`) |
| `aln_alloc.h` | new code (MIT): `aln_malloc`/`aln_calloc`/`aln_realloc`/`aln_strdup`, which exit with a message on allocation failure; every allocation in the files above goes through them (upstream dereferences the result unchecked) |
| `aln_bwt.h`, `aln_bwt.cpp` | bwa's FM-index API (`bwt_occ`, `bwt_2occ`, `bwt_2occ4`, `bwt_sa`, plus the new `bwt_sa_batch`) re-implemented over bwa-mem3's own index (`FMI_search`); `bwt_match_exact_alt` is copied from upstream `bwt.c` |

## Modifications

Each change to upstream-derived code adds a line here.

- `--known-snvs`: `bwtaln.h` adds selected-allele and original-reference edit-distance fields to alternative hits, and plain-search completeness and the -R stop (`top2b`) to reads. `bwtaln.cpp` preserves both when sharing duplicate searches and supports candidate-aware methylation discovery: each read's ALT-window rows, horizon and flags (`aln_meth_extra_t`) are scored when its search job starts, duplicate reads share a search only with equal ones, and a copy of an ALT-window search keeps all its rows. `bwtgap.cpp`/`bwtgap.h` record whether a search ended on its -R stop. `bwtaln.h` adds an internal mode bit, `BWA_MODE_KEEP_DIFF`, which `gap_job_hit` (not upstream's `bwt_match_gap`) reads so the plain ALT-window search keeps its difference budget under positive `-e` without `-N`, and so that search and the second searches (`ks_research`) let no hit past their own ceiling hide one within it at the same SA interval (hits within a search's own ceiling keep stock's rules). `bwape.cpp`/`bwape.h` add allele-bearing explicit hit lists, reference-span pairing and single-allele mate rescue. `bwase.cpp`/`bwase.h` refine primary and alternative CIGARs against the selected ALT, then compute MD/NM against the original reference (retaining methylation conversion accounting under `--meth`). `bwtgap.h` exposes the batch-search interfaces used by the extra searches. These paths are opt-in; ordinary records without the option retain the stock path.

- `aln_bwt.cpp`: `bwt_match_exact_alt` is upstream's body verbatim, moved into
  `namespace bwa_aln`. The occ and SA functions are new code with bwa's
  semantics, computed from bwa-mem3's checkpointed occ table instead of bwa's
  interleaved 2-bit `.bwt` layout.
- `bwtaln.h`: upstream's types and constants unchanged, moved into
  `namespace bwa_aln` (the `bwt_t`/`bwtint_t` types come from `aln_bwt.h`). Dropped:
  `SAI_MAGIC`, the `extern "C"` function declarations and `bwa_bam_open`.
- `bwaseqio.cpp`/`bwaseqio.h`: `bwa_seq_open`, `bwa_seq_close`, `seq_reverse`,
  `bwa_trim_read`, `bwa_read_seq` and `bwa_free_read_seq` are upstream's bodies, in
  `namespace bwa_aln`. Dropped: BAM input (`bwa_bam_open`, `bwa_read_bam`, the `is_bam`
  branches and `bamlite.h`). Input is opened with `xzopen` (zlib `gzopen`, or
  `gzdopen` on stdin for `-`), as bwa does. `nst_nt4_table` is upstream's table, kept
  local because bwa-mem3's differs at `'-'` (5 upstream, 4 here). Parsing uses
  bwa-mem3's `kseq.h`, whose record handling matches upstream's; its differences are
  an OOM guard, a wider `kseq_read` return type and extra sequence-buffer slack.
  `bwa_seq_close` reports a failed `gzclose` and returns -1 instead of exiting (upstream's
  `err_gzclose`), so the driver still completes the output (a BAM gets its EOF block) before
  exiting 1. `bwa_read_seq` still ends a batch at a malformed record (`kseq_read` -2) as
  upstream does, so the batches and the reads are unchanged, but it names the record on stderr
  and counts it (`bwa_seq_n_bad`), and the driver then exits 1 where stock exits 0.
- `bwtgap.cpp`/`bwtgap.h`: `gap_init_stack*`, `gap_destroy_stack`, `bwt_match_gap` and the
  stack helpers are upstream's bodies, in `namespace bwa_aln`. `bwt_match_gap` has no production
  caller: the search runs `gap_job_*` (below), and `bwt_match_gap` is kept as the in-tree
  reference the unit tests check `gap_job_run` against. Dropped: the `extern "C"`
  block, the malloc wrappers and the `bwa_aln2seq` declaration (ported with the SAM
  code). Added to `bwtgap.h`: declarations for `gap_init_opt`, `bwa_cal_maxdiff` and
  `bwt_cal_width` (upstream declares them in `bwtaln.h`), plus `aln_search_batch`,
  `aln_batch_max_gapo`, `read_claim_t`/`ALN_CLAIM_CHUNK`, `ALN_GROUP`, `aln_dup_state_t`, the
  `ALN_DUP_*` constants, `detail::find_dup_reads` and the `detail::dup_sample_*` checks,
  `gap_job_t` with its option copy `gap_job_const_t`,
  `width_walk_t`/`width_walk_init`/`width_walk_run`, `gap_slot_core_t`/`GAP_SLOT_*`/`gap_slots_run`,
  the chunked stack
  (`gap_chunk_t`, `gap_pool_t`, `gap_bucket_t`, `gap_cstack_t` and their init, release and destroy
  functions, `ALN_POOL_KEEP`) and the out-of-line push, pop and reset wrappers the unit tests use
  (`gap_stack_push_ext`, `gap_stack_pop_ext`, `gap_stack_reset_ext`, `gap_cstack_push_ext`,
  `gap_cstack_pop_ext`), which are new. Score arithmetic is widened, the optimistic stack bound
  of both stacks saturates at 2048 (the 11-bit packed score capacity), and an actual score
  outside the stack or packed range exits 1 with a diagnostic before indexing or packing. A
  large optimistic bound alone does not reject a search whose actual scores fit.
- `bwtaln.cpp`: `gap_init_opt`, `bwa_cal_maxdiff` and `bwt_cal_width` are upstream's
  bodies. `bwa_cal_sa_reg_gap` differs in three ways. (1) The read is complemented into
  a per-thread scratch buffer instead of in place, and `name`, `seq`, `rseq` and `qual`
  are no longer freed, so the SAM stage can use the same reads. (2) The batch-wide
  `max_len`, the `max_diff` derived from it and the `max_gapo` cap are computed once in
  `aln_search_batch` before the threads start (upstream repeats the same computation in
  every thread) and passed down; the per-read `max_diff` is recomputed per read as
  upstream does. (3) The thread count is a parameter rather than `opt->n_threads`, and the
  threads claim chunks of consecutive reads from a shared counter instead of taking
  `i % n_threads == tid` (see "Dynamic read claiming" below). Dropped: `bwa_aln_core` (the
  `.sai` writer and read loop), `bwa_open_reads`, `bwa_aln` (option parsing and usage) and the
  `HAVE_PTHREAD` conditionals (pthreads are always used). Every object here is built with
  `-ffp-contract=off` (Makefile) so the floating-point code in `bwape.cpp` (named below) rounds
  as a stock build without FP contraction does; `bwa_cal_maxdiff` itself has no multiply-add to fuse.
- `bwase.cpp`/`bwase.h`: `bwa_aln2seq_core`, `bwa_aln2seq`, `bwa_approx_mapQ`, `bwa_sa2pos` (now
  `bwt_sa` plus its split-out tail `bwa_pos_from_sa`), `bwa_cal_pac_pos_core`, `bwa_refine_gapped_core`, `bwa_cal_md1`, `bwa_correct_trimmed`,
  `pos_end`, `bwa_print_sam1` and `bwase_initialize` are upstream's bodies, in
  `namespace bwa_aln`, with these changes: `bwa_print_sam1` and the header writer append to
  a `kstring_t` instead of writing to stdout (`bwa_print_seq` likewise); `bwa_cal_pac_pos`
  takes the `bwt_t` as a parameter instead of reloading `.bwt` and `.sa` from disk, and
  `bwa_refine_gapped` always receives the packed reference (upstream's `NULL` branch that
  reads `.pac` is dropped); the `.sai` reading, `bwa_sai2sam_se_core` and the samse command
  line are not ported (alignments come from the search's `aln` arrays, and the driver is
  `aln_main.cpp`); `bwa_print_sam1`, `bwa_cal_md1` and the header writer format numbers and strings with `kputs`/`kputc`/`kputl` instead of `ksprintf` (same text; libc's `vfprintf` takes a process-wide locale lock that serialises the formatting threads on macOS); and `bwa_print_sam1` / `bwa_refine_gapped_core` have C++ casts. Output
  goes to a sink that writes per batch, in read order.
- `bwase.cpp`: `bns_cnt_ambi` is upstream `bntseq.c`'s body, kept as the file-local
  `aln_bns_cnt_ambi`. bwa-mem3's own `bns_cnt_ambi` counts every overlapping N run (upstream
  stops at the first), which would change the `XN` tag. `bns_get_seq` is not copied:
  `bwa_refine_gapped_core` reads its reference window with bwa-mem3's `bns_get_seq_into`, which
  has upstream's clamp, swap and bridge rules and fills a caller buffer.
- `aln_print_sam_hdr` follows bwa **0.7.19's** header output, not the Apache2 branch's
  `bwa_print_sam_hdr`. The branch prints `@SQ` before `@HD` and finds `@HD` anywhere in the
  `-r` text; the release prints `@HD` first (unless a line of the `-r` text starts `@HD<tab>`),
  then `@SQ`, then the `-r` text. The release is the parity target, so its order is used. The
  `@PG` line is bwa-mem3's own (same builder as `mem`); parity checks drop `@PG` lines.
  One deliberate divergence: when a line of the `-r` text starts `@HD<tab>`, the release writes
  it after `@SQ`, which breaks the SAM rule that `@HD` comes first. `aln_print_sam_hdr` writes
  the first such line first instead, in place of the default, and drops it and any other `@HD`
  from the `-r` text it writes after `@SQ`, as `mem`'s header builder does.
  The release's warning for it is kept (`aln_warn_user_hd`, at `bwa_verbose >= 2`, once per
  run), naming `-r` and with aln's `[W::aln]` prefix where the release's names `-H` and
  `[W::bwa_print_sam_hdr]`. Without an `@HD` in `-r`, the
  header is the release's byte for byte.
- `bwa-mem3 aln` differs from running `bwa aln` then `bwa samse` in its command line: it takes
  `aln`'s options, `-f` and `-r` (samse's and sampe's), and `--max-xa-hits` for samse's and
  sampe's `-n`. `-b`, `-0`, `-1` and `-2` (BAM input) are not accepted. `-r` with a literal tab
  is rejected as stock does (bwa-mem3's `bwa_set_rg` alone would accept it). `--bam` and
  `--bam-level` are new; `--bam` compresses on `-t` BGZF threads (the same bytes). Numbers are
  parsed strictly (stock's `atoi` turns `abc` into 0), and values stock accepts but cannot run
  are refused before the index loads: a negative `-l` (stock writes before its seed-width
  buffer, or the port's `resize` threw), `-m`, `-M`, `-O`, `-E`, `-B` (every read dropped) or
  integer `-n`, and penalties with `-o` that leave fewer priority stacks than the scores pushed
  (`-M 0 -O 0 -E 0`, or `-o` below -1 cancelling the others). `aln ref - -` and an `-f` that
  names an input are refused too. None of these changes a run stock completes.
- `srand48(bns->seed)` is called once per run, before the first batch, and `bwa_aln2seq_core` runs
  serially in read order, so the random choice among equally good hits is the same as stock's
  and does not depend on `-t`.
- `bwape.cpp`/`bwape.h`: `bwa_init_pe_opt`, `infer_isize`, `pairing`, `bwa_sw_core` and `bwa_paired_sw` are
  upstream's bodies in `namespace bwa_aln`; `bwa_cal_pac_pos_pe` is upstream's with these changes. Each read's
  alignments come from its own `aln` / `n_aln` (upstream reads them from the `.sai` and keeps a backup copy per
  read, which is not needed here); the BWT is a parameter; `infer_isize` is exported (the unit tests call it).
  Dropped: the dead `if (0 && ...)` hash-table branch and `g_hash` (so `-P` has no effect), the `.sai` reading
  and the sampe command line, the per-step timing lines on stderr, and the branch that loads the reference when
  the caller gives none (it is always the in-memory packed copy). `g_log_n` (bwase.cpp) is now shared with it. The
  mate alignment in `bwa_sw_core` calls bwa-mem3's `ksw_align` and `ksw_global`, which match stock's up to cosmetics;
  `aln_parity.sh` is the check. `infer_isize`'s `erfc`/`sqrt` loop, the pairing score's `log`/`erfc` and the
  `int += double` arithmetic in `bwa_paired_sw_core` are kept verbatim on the default path; the objects are built with `-ffp-contract=off`.
  On the default path, the one change in `pairing` is the conversion of that score's insert-size penalty to `int`: a non-finite penalty
  (an underflowed tail, or 0/0) is undefined to convert, and `pair_insert_penalty` defines it as `INT_MIN`, the value
  x86-64 builds of stock produce, so the ranking is stock x86-64's on every target. On aarch64,
  the changed runner-up cost can change MAPQ at extreme mismatch penalties even when the selected positions agree
  ([#803](https://github.com/fg-labs/bwa-mem3/pull/803)); `--meth` and `--short-insert` pairing skip such a candidate instead
  ([#751](https://github.com/fg-labs/bwa-mem3/pull/751)).
- `bwtaln.h`, `bwape.cpp`/`bwape.h`: the default-zero `pe_opt_t::short_insert` enables
  `--short-insert` for ordinary and methylation-aware paired alignment. `infer_isize`
  then floors the lower interquartile fence at one base instead of the batch's longest
  read, clears failed estimates, and rejects nonfinite mean/SD before integer conversion.
  Previous-valid-estimate fallback is unchanged and `-A` still overrides estimation.
  Pairing and methylation cap rescue reject insert-likelihood calculations that underflow
  or produce unrepresentable integer penalties under this option. These opt-in changes can alter pair selection, proper-pair flags,
  MAPQ and rescue windows. Pairing also accepts a reverse read that starts at the same base as its forward read; the outer span must still be at least the longer read, but measured after `-q` trimming where stock counts the whole read ([#811](https://github.com/fg-labs/bwa-mem3/pull/811)); the other geometry requirements are kept (the reverse read may not start before the forward read, and the insert must fit the estimate). Mate rescue (and `--meth` cap rescue) may also search the anchor's own span, keeping a rescued mate inside the fragment the anchor implies and soft-clipping an overhang.
  Without the option, the stock inference and scoring behavior is preserved.
- `bwtaln.h`, `bwape.cpp`/`bwape.h`, `aln_meth.cpp`: the default-zero `pe_opt_t::ref_span_insert`
  enables `--ref-span-insert`, which measures inserts from alignment reference spans (len + n_del -
  n_ins, i.e. len + ref_shift) where stock uses read lengths. `infer_isize` (new `ref_span`
  parameter) ends each observation at the later read's `pos + len + ref_shift` (on equal starts, read
  2's when it alone is reverse, as pairing measures a coincident pair) and floors the lower fence at the
  longest `len + ref_shift` rather than the longest `len`. `pairing` takes the
  reverse hit's end, and the minimum outer span, from per-hit spans (the minimum adds each read's
  trimmed bases, as stock's full-length floor does, except under `--short-insert` without `-A`): from `bwt_aln1_t::n_del`/`n_ins`,
  or for `--meth` from the `span` array `bwa_pe_pairing_same_contig` now accepts (each
  `aln_meth_hit_t::span`); a read takes the selected hit's fields and `ref_shift` even when it keeps its
  start and strand (stock installs a hit only when the read moves, and keeps the old `ref_shift`); `--meth`
  then re-selects the end's hit by its start, strand, span and cost, not the first hit at that start. `bwa_pe_pair_grouped` places each reverse hit from its own span rather than the read's
  best hit's. `aln_rescue_anchor_end` gives mate rescue the anchor's reference end (both paths), and
  `--meth` cap rescue, whose inserts already come from spans, takes its minimum outer span from the
  two spans. Cap rescue, which has no stock counterpart, takes the anchor's end as mate rescue does: a
  reverse anchor's window and, without `--short-insert`, a forward anchor's floor start from its
  read-length end, or from its reference end under the option. TLEN is unchanged: `pos_5` already uses the CIGAR. Every change branches once per pair
  or hit on the option; without it the stock arithmetic runs unchanged.
- `bwtaln.h`, `bwape.cpp`/`bwape.h`, `aln_meth.cpp`, `aln_main.cpp`: the `pe_opt_t::exact_rescue_window`
  field (appended; zero from `bwa_init_pe_opt`) enables `--exact-rescue-window`, which `aln_main.cpp`
  sets by default under `--meth` unless `--no-exact-rescue-window` is given. The rescue-window
  arithmetic of `bwa_paired_sw_core`'s `__set_rght_coor`/`__set_left_coor` moved into
  `aln_rescue_window`, which the `--meth` mate rescue shares. Without the option it is stock's
  expression for expression (start truncated, then start + 6 std + 2 len truncated); with it each
  bound is the anchor-relative offset rounded outward (`floor` for the start, `ceil` for the end),
  and `--meth` cap rescue takes the same window, from the same anchor end (a reverse anchor's read
  length, or its reference span under `--ref-span-insert`), instead of truncating its own two doubles.
- Paired-end driver (`aln_run_pe`, new code). `bwa-mem3 aln [options] <prefix> <R1.fq> <R2.fq>` is `aln` on each
  file followed by `sampe`. Per batch of 0x40000 reads from each file: R1's reads are read, then R2's (stock
  order); each file is searched as its own batch, because stock runs `aln` on each file separately and the
  batch-wide gap-open cap depends on the longest read of the batch; `bwa_pe_aln2seq`, the one stage that draws
  from `drand48`, runs serially in read order; the insert size is estimated (a barrier), with the previous
  batch's estimate carried over when this batch gives none; then pairing (which breaks ties with a hash, not
  the RNG), the mate Smith-Waterman, the gapped refinement and the output run in parallel, each pair printed
  as read 1 then read 2 (see the stage list below). sampe's options are `-a`, `-s`,
  `-A`, `-c` and `-P` (as stock), `--max-occ` (sampe `-o`), `--max-xa-hits` (sampe `-n`, shared with the
  single-end XA limit) and `--max-xa-hits-discordant` (sampe `-N`). Where stock sampe takes the options saved in
  R2's `.sai` for both ends, one option set serves both files here. When the two files give different read
  counts in a batch, sampe's rule is kept (the count of R2) and a warning is written to stderr; if R2 has more
  reads than R1 the count of R1 is used, where sampe would read past R1's reads. A pair whose names differ after
  the `/1` and `/2` trim stops the run with an error after that pair is written, as sampe does.
- The batch-wide `max_gapo` cap does not change any output, so searching the two files of a pair separately or
  together gives the same hits and the same `-m` behaviour. A gap open is tried only from an entry with at least one
  difference still allowed, so its gap opens stay below `min(-o, differences allowed for the file's longest read)`,
  and a larger cap never lets a further entry in. The driver still searches each file as its own batch, as stock does.
- `bwase.cpp`: `aln_print_sam_hdr` is new code that follows the 0.7.19 release's header
  order, except that a `-r` `@HD` is written first. Its record tests use bwa-mem3's
  `bwa_hdr_text_has_type`, `bwa_hdr_first_HD` and `bwa_hdr_append_without_HD`, shared with `mem`.
- `aln_main.cpp`: new code. Inputs and existing `-f` paths are checked before the index loads.
  Absent output paths are left untouched until the real open after loading the index, which
  reports creation failures. Help text lists each option with its stock default and source command.
- `bwape.cpp`/`bwape.h`: `bwa_cal_pac_pos_pe` is cut into its four stages, `bwa_pe_aln2seq` (the
  `drand48` draws), `bwa_pe_se_pos`, `bwa_pe_isize` (`infer_isize` and the `last_ii` fallback) and
  `bwa_pe_pair`, each holding upstream's loop body unchanged apart from the batched SA lookups (see
  "Batched SA lookups" below); `bwa_cal_pac_pos_pe` calls them in turn
  (the driver calls the stages itself; `bwa_cal_pac_pos_pe` is kept for the unit tests).
  `bwa_paired_sw` is likewise split into `bwa_paired_sw_core` (the loop, adding to the counts) and
  `bwa_paired_sw_report` (the two stderr lines); the wrapper itself is not kept. The `bwa_aln2seq_core` calls in `bwa_pe_pair` use
  `set_main = 0` and never reach the sampling branch (`rest` there equals the hits still to place, so
  no interval exceeds it), so that stage draws nothing.
- The driver runs the stages after the search on `kt_for` (stage order below). Single end: the `drand48`
  pass (`bwa_aln2seq_core`) runs serially over the batch in read order, then position, refinement, MD,
  trim correction and SAM text run in parallel on slices of the batch (`bwa_cal_pac_pos`,
  `bwa_refine_gapped` and `bwa_print_sam1` unchanged apart from `bwa_cal_pac_pos`'s batched SA
  lookups, on each slice). Paired end: `bwa_pe_aln2seq`
  serially in stock order (pair by pair, read 1 then read 2), `bwa_pe_se_pos` in parallel,
  `bwa_pe_isize` as a barrier, then pairing, mate Smith-Waterman, refinement and each pair's records in
  parallel. Each slice's text goes to its thread's buffer, and the slices are written in read order; a
  pair with mismatched names still ends the output after that pair.
- Interleaved search. `bwtgap.cpp` gains `gap_job_start` and `gap_job_run` (new code, appended; the
  upstream functions above them are unchanged): `bwt_match_gap`'s loop for one read as a resumable job,
  which stops just before each `bwt_2occ4` lookup after prefetching the two Occ blocks the lookup
  reads (`bwt_prefetch_occ`, new; now inline in `aln_bwt.h`). The loop body is upstream's, statement for
  statement, with its locals moved into the job. In `bwtaln.cpp`, `bwa_cal_sa_reg_gap` is replaced by
  `bwa_cal_sa_reg_gap_group`, which prepares each read as upstream does (widths, per-read
  `max_diff` and `seed_len`, complemented copy) and keeps `ALN_GROUP` of the thread's reads in
  flight, each with its own stack and widths, stepping them in turn so several Occ misses overlap.
  Each read's hits are exactly what `bwt_match_gap` returns for it, except under `BWA_MODE_KEEP_DIFF`, which only `gap_job_hit` reads (below); `aln_sai_parity.sh` is the
  check. The search still runs on fresh pthreads per batch as upstream does (moving it onto
  `kt_for_nt` would need per-thread slot state and a fresh throughput A/B; see the comment on
  `search_reads`). Each slot's stack is the chunked stack described below. A
  slot's seed-width buffer is sized on the first read longer than `-l` (upstream's single per-thread
  `calloc` of `-l` + 1 entries is never touched for shorter reads; zero-filling one per slot up
  front cost `ALN_GROUP` x 16 bytes x `-l` per thread, gigabytes for the large `-l` used to turn
  seeding off). The hits do not depend on the group depth (`ALN_GROUP`, see the chunked stack
  below).
- Failure handling (new code, no output change). Allocations go through `aln_alloc.h` instead of the
  bare libc calls. The three `assert`s in `bwa_refine_gapped_core` (window inside the packed reference,
  window length, a CIGAR was produced) are `xassert`, so they hold in a build with `NDEBUG` defined too.
  If `pthread_create` fails, the search (`search_reads`) runs a worker on the calling thread in
  place of the missing threads; it claims reads from the shared counter like the others, so no read
  is left unsearched.
- Interleaved exact-match walks (new code). When an entry has no differences left, `gap_job_run` runs
  `bwt_match_exact_alt`'s loop itself, one base per call: it prefetches the two Occ blocks of the
  next `bwt_2occ` and yields, and the next call does that lookup and updates `k`/`l` as
  `bwt_match_exact_alt` does, with its early exit on `k > l` (its N check is kept but cannot fire
  here: an N forces a width restart, so no entry reaches the tail with an N ahead). The hit, if any, is then
  handled by the same code as before (moved into `gap_job_hit`). `bwt_match_exact_alt` and
  `bwt_match_gap` themselves are unchanged. Likewise, `bwa_cal_sa_reg_gap_group` computes a read's
  two widths (whole read and seed) with `width_walk_run`, `bwt_cal_width`'s loop as a resumable walk
  that yields before each `bwt_2occ`, so they overlap the other slots' lookups; `bwt_cal_width` is
  unchanged and still used by the unit tests as the reference. Per read, the same lookups are done:
  the search's in the same order as before, while the whole-read and seed width walks, which share
  no state, now take turns. Only the interleaving changes; the output does not.
- Chunked search stack (new code). The interleaved search no longer uses upstream's `gap_stack_t`:
  `gap_cstack_t` (`bwtgap.cpp`) has the same score buckets, the same `best` and entry counts and the
  same push and pop statements (apart from the whole-entry store below), but each bucket is a chain
  of fixed-size chunks (`GAP_CHUNK_BYTES`, 16 KiB, 511 entries) rather than an array that doubles on
  its own. A push that finds its bucket's top chunk full (or no chunk) takes one from a per-thread
  pool; a pop that empties one gives it back; a finished read gives back all of its stack's chunks.
  So the memory the stacks hold follows the entries in use rather than every bucket's high-water
  mark, which lets `bwa_cal_sa_reg_gap_group` keep more reads in flight per thread for less peak
  memory than 8 took with the array stacks. `ALN_GROUP` is 12 on arm64, where it measured faster
  than 8 on Apple M3 Ultra (4-11% wall), Graviton4 and Graviton3; on the Gravitons, against 8 with
  the same chunked stacks, it held up to about 0.1 GiB more at peak at `-t 16` on deep searches.
  Other arm64 cores were not measured and inherit 12. It is 8 on x86-64, where 12 measured slower,
  and on any other target (see the comment at `ALN_GROUP` in `bwtgap.h`; a unit test pins the value
  per target). The pool keeps at most 256 free chunks (`ALN_POOL_KEEP`, 4 MiB) per thread and frees
  the rest; a 1,024-chunk pool measured no faster and held about 0.2 GiB more at peak. Within a
  bucket the last entry pushed is popped first, as in the array, and the bucket popped is chosen by
  the same code, so entries come off in the same order and each read's hits are unchanged.
  `bwt_match_gap` keeps upstream's `gap_stack_t` and is the unit tests' reference.
- Whole-entry push (new code). `gap_cpush` builds the entry in a local `gap_entry_t`, sets every field
  (`n_seed_mm` to 0) and stores it in one piece. Upstream's `gap_push` assigns `n_mm`, `n_gapo`,
  `n_gape` and `state` into the slot's bitfield word, which the compiler turns into a load of that
  word to keep `n_seed_mm`; the slot is often a line not yet in cache, so the load stalled. Nothing
  reads `n_seed_mm`, so the entries popped are the same. `gap_push` is unchanged and still used by
  `bwt_match_gap`.
- Top-of-stack forwarding (new code). After expanding an entry, the job step stores each child but
  the last as before and keeps the last in registers. If its score is at most the stack's best bucket
  once the others are stored, it is the entry the next pop would return (the last entry of the lowest
  non-empty bucket), so the loop continues with it directly; otherwise it is stored and the pop runs.
  The loop top counts a forwarded entry as on the stack (the empty-stack test, `max_entries` and the
  `-m` break see the count a push would give), and a push followed by that pop would leave every
  bucket count, the total and `best` as they are, so the entries searched, their order and every
  break are unchanged.
- Hot-loop layout (new code). `bwt_occ`, `bwt_2occ`, `bwt_2occ4` and `bwt_prefetch_occ` are defined
  inline in `aln_bwt.h` (same bodies), reading the occ table through a pointer cached in `bwt_t`, so
  the job step and the width walks no longer call into `aln_bwt.cpp` for them (`bwt_2occ4` is left
  to the compiler's inlining choice: forcing it inline measured slower on x86-64 and arm64). In
  `bwtgap.cpp` the search's stack helpers are forced inline and its rare paths (a found hit, a stack
  chunk taken from or given back to the pool) are kept out of line. Code placement only; the
  statements run are the same.
- Job layout (new code). `gap_job_t` puts the fields the job step reads on every call first (resume
  state, inputs, then `c`, a copy of the options it reads, made by `gap_job_start`), and two
  expressions are precomputed: `seed_off = len - seed_len` per read, and `score_cut`, the score above
  which the search stops (`best_score + s_mm`, updated where `best_score` is, or the largest packed
  score under `NONSTOP`, where upstream skips the test). The cut is computed in 64 bits and clamped
  to the packed score range, which leaves every comparison with a packed score unchanged.
- Slot loop (new code). `gap_slots_run` (`bwtgap.cpp`) is the loop of `bwa_cal_sa_reg_gap_group` over
  its slots, with the job step (`gap_job_step`, also behind `gap_job_run` for the unit tests) and the
  width-walk step inlined, so stepping a slot is no longer a call; it returns to the driver only
  when a read's widths are done (the driver starts its search) or its search is done (the driver
  takes the hits and refills the slot). `width_walk_init`/`width_walk_run` move from `bwtaln.cpp` to `bwtgap.cpp` for
  this. Only the interleaving of the reads changes; each read's steps and hits are the same.
- Dynamic read claiming (new code). Upstream deals the reads to the threads round-robin (thread `t`
  searches reads `t`, `t + n_threads`, ...); reads differ widely in cost, so threads finished the
  batch unevenly. Each thread now claims `ALN_CLAIM_CHUNK` (64) consecutive reads at a time from a
  shared atomic counter (`read_claim_t`) and keeps its `ALN_GROUP` slots fed across chunks. A read's
  hits do not depend on which thread searches it, so the output is the same at any thread count.
- Duplicate reads (new code, `bwtaln.cpp`). A read's hits depend only on its bases, its length and
  the batch's options (the per-read `max_diff` and `seed_len` follow the length; the batch-wide
  `max_gapo` cap is computed from every read first), so a batch with duplicates is searched once per
  distinct read. `detail::find_dup_reads` points every read at the first read of the batch with the
  same length and bases: a fingerprint of the length and every base, read 8 at a time as 64-bit
  words (computed on the thread pool, `kt_for_nt`), then one table pass on the calling thread with
  a full compare. The distinct reads are moved to the front of the batch (the duplicates set
  aside), searched there by the unchanged search, and every read moved back to its index; every
  later copy gets its own copy of the first one's `aln`. Duplicates are found within one batch
  only. Everything after the search, the `drand48` pass included, still runs per read, so the
  output is unchanged. A batch without duplicates runs the same search code as before; what it
  pays is the check. `detail::dup_sample_check` first samples the batch twice: about 1 read in 32
  chosen by a key of the length and three 8-base words (start, middle, end), so that every copy of
  a read is in or out together, and every 32nd read by position, which catches a read with many
  copies whose key is not sampled. The full pass runs when either sample has at least 1 duplicate
  per 200 reads (`ALN_DUP_MIN_RATIO`), when the batch is under `ALN_DUP_SAMPLE_MIN` reads, or when
  the key sample is far from its expected size. A batch the samples or the full pass find with
  fewer duplicates than that is searched read by read, and turns the check off for the next 7
  batches of its stream (`ALN_DUP_RECHECK`; `aln_dup_state_t`, which the driver keeps once for
  single-end and once per file for paired-end, since one mate's batches need not look like the
  other's); a read searched rather than copied gets the same hits. The full pass holds 8 bytes of
  fingerprint and 8 of indexes per read, a table of 16 to 32 bytes per read, and the duplicates'
  set-aside entries (about 200 bytes each), all freed after the batch; peak RSS measured 30-40 MB
  higher on inputs with many duplicates. `aln_run_se`/`aln_run_pe` report at `-v
  4` how many reads of each batch shared a search; `share_dup_search` (a test hook) turns the
  sharing off.
- Read-ahead (new code, `aln_main.cpp`). `aln_run_se` and `aln_run_pe` read and parse the next
  batch (for paired-end, the next R1 batch and then, if it is non-empty, the next R2 batch) on a
  helper thread, one thread on top of `-t`, while the current batch is searched, paired and
  written, so the threads no longer wait on the input between batches. The batches are processed
  and written in input order, the `drand48` pass and the insert-size carry-over stay serial and in
  order, and each stream is read by one thread at a time, so the output is unchanged; a run that
  stops early (pair names that differ, one file ending first, a write error) stops at the same
  record. A gzip read error of the input does not exit on the helper (stock's `err_gzread` exits
  inside the read): the reader keeps it (`bwa_seq_defer_read_errors`, `bwaseqio.cpp`), and after
  writing the current batch, where stock's read of the next batch would have failed, the driver
  prints the same message and returns 1 (stock exits 1 there; returning lets the caller close the
  output, so a BAM is terminated, as for a failed close of the input). The records written are
  stock's. One extra batch is held in memory. On stderr, messages printed while reading
  (malformed records, trimming) can come before the previous batch's progress line, and after an
  early stop the batch already read ahead (which is never aligned) has been parsed, so its
  messages are printed too, and the run exits only once that read is done (a blocked read cannot
  be interrupted safely; if the helper thread could not be created, that read is skipped instead).
  An allocation failure while reading still exits on the helper thread.
- Batched SA lookups (new code). `bwt_sa_batch` (`aln_bwt.cpp`) gives `bwt_sa` for an array of rows,
  walking up to `SA_RESOLVE_LANES_DEFAULT` (`FMI_search.h`) rows at once with each lane's next Occ
  block or SA sample prefetched, as mem's SA resolver does; each result depends on its row alone
  (row 0 gives `(bwtint_t)-1`, as `bwt_sa`). `bwa_sa2pos` is split into `bwt_sa` and its tail,
  `bwa_pos_from_sa`, unchanged. `bwa_cal_pac_pos` and `bwa_pe_se_pos` collect the rows their loop
  looks up, in the loop's order, resolve them in one call, then run upstream's loop taking each
  result in turn. `bwa_pe_pair` takes the pairs in groups of consecutive pairs whose weight
  (pairing rows, plus an upper bound on the extra hits their bodies can generate, plus one per
  pair) is at most `ALN_PE_GROUP_ROWS` (8,192); a heavier pair is a group alone, so each group
  buffer holds at most that many entries or one pair's rows, which upstream holds for that pair
  too. Per group it resolves the group's pairing rows, runs upstream's body pair by pair up to the
  extra hits' lookups (each pair's array is built in upstream's push order, so `pairing` sees the
  same input), then resolves the group's extra-hit rows and finishes each pair. A pair over
  `max_occ` still skips its extra hits. A pair's body reads and writes only that pair's reads, and
  no stage here draws from `drand48`, so the output is the same as upstream's single pass.
- Pairing sort (new code). `pairing` sorts its (position, k<<2 | strand<<1 | end) rows with
  `aln_pair_sort` in place of `ks_introsort_128`. Both order rows by the whole (x, y), so rows equal
  under that order are identical bytes and the sorted array is the same whichever sort makes it.
  Below 256 rows, or when the key below does not fit, `aln_pair_sort` is `pdqsort_128`. From 256
  rows it is an LSD radix sort on the 63-bit key `((x - x_min) << by) | y`, where `by` is the bit
  width of the rows' largest y: `x - x_min` does not wrap and `y < 2^by`, so the key orders the rows
  exactly as (x, y) does. The keys and the sort's second buffer use the array's own 2n words (key i
  is written to word i once row i has been read), so it allocates nothing.
- No-hit proof (new code, `aln_plain_prove_nohit` in `aln_meth.cpp`). The `--meth` pigeonhole proof
  (`aln_meth_pigeonhole`, `aln_meth_prove.h`) also runs on the plain index, whose text is `pac` with
  each `.amb` run read as any base (`aln_meth_ref_t::plain`). Under `BWA_MODE_GAPE` (no `-e`), every
  stock hit is an alignment of the read within `max_diff` unit edits, and the search's other limits
  (seed, gap opens, end skips, `-m`) only remove paths. A read with `max_diff` >= 3 and no exact
  occurrence (its whole-read width walk restarted) is eligible for the proof in `gap_job_start`,
  before its search starts (the cost gate below decides whether it is tried); if the proof shows
  that no such alignment exists, the read ends there with no hit, which is how the full search would
  end. Penalties under which a score within the limits might not fit the search stack
  (`gap_scores_fit`) keep every read on the search, which still exits on such a score. The search
  loop itself is unchanged. Off under `--known-snvs`. Whether the proof runs changes only when a
  no-hit search stops, so a gate decides it by cost, from two measurements. Per 4-base read-length
  bin, the proven rate: reads with a hit elsewhere, or windows that survive, are tried for nothing,
  so a bin is tried while it proves at least half of its last 64 or so attempts. For the run,
  whether a proof saves more time than it takes: a proof saves the rest of a no-hit search, which is
  long on a large genome and short on a small one, and costs about the same either way, so on a
  small genome it can cost more than the search it ends. The gate keeps the time attempts take and
  samples of the time a proven read's search takes, and tries the proof while proven rate x saved >
  time taken over the bins it tries. A sample is a probe: a read tried and proven whose search runs
  anyway (same result), timed from the proof to the end; the search interleaves `ALN_GROUP` reads in
  turns of one lookup, so the read's share is that interval, less the thread's proofs within it,
  over `ALN_GROUP`. The comparison is made on a trial: 4,096 attempts (and 256 samples) during which
  the proof runs wherever a bin proves, with about one attempt in 4.5 a probe (each thread draws its
  next probe from 1 to 8 attempts on), so both sides are measured with the proof running. The first
  half of a trial is not counted, nor is a probe that started before the windows last started again
  (at the trial's midpoint or a new trial) and finished after: a run's first proofs are several
  times slower than the rest, because they touch index pages the search does not (the suffix array
  and the text), which are mapped in on first use when the index is attached from shared memory, and the first probes to
  finish are the shortest searches. The estimate is first read at the trial's end, except that a
  trial is given up in its first half (from 512 attempts and 64 samples on) once the proof would not
  pay even at a quarter of its measured cost, as on a small genome. A run the trial leaves off
  starts another after 1,048,576 eligible reads of bins that prove, the wait doubling per trial that
  ends off up to 16,777,216 and going back to 1,048,576 once a trial ends on, since the few probes
  of a run that is off cannot outweigh a window of attempts that says the proof does not pay. Some
  eligible reads are probes whatever the state, so the estimates follow the input: each thread counts
  down to its next probe per bin from a countdown drawn from 1 to a gap, so a probe comes about every
  (gap + 1) / 2 eligible reads. The gap is 64 where the proof runs; where it does not, it starts at
  1,024 and doubles after each probe that leaves it off, up to 16,384, so a bin or a run the proof
  does not pay for costs little. The windows
  are the run's, shared by the search threads (relaxed atomics, updated once per attempt). A probe's
  start times are kept in its search thread's own table, one entry per slot, and the job holds only
  the entry's index (`gap_job_t::probe_entry`, in the job's tail padding), so `gap_job_t` and
  `gap_slot_core_t` keep their sizes (256 and 368 bytes on 64-bit targets) and every offset the
  search loop reads. On the whole genome, unconverted EM-seq reads (mostly unmapped) keep the proof
  on; bins where most reads have a hit, and small genomes, turn it off. The search threads are
  started per batch, so the proof scratch is the run's: one per thread, allocated and sized by
  `aln_plain_prove_begin` on the calling thread and lent to each batch's threads (a scratch
  allocated by every batch's threads in their own allocator heaps raised peak RSS by about 30 MB); a
  scratch left above 1 MiB by a proof is released.

## Methylation candidate ranking and stock accounting

Under `aln --meth`, converted-space search finds hits within the user's discovery limits. Each SA row of a hit is scored on the original reference along the search path that found it (`score_path`), as stock aln scores a hit by its path: the path's gaps place the row's alignment and there is no window realignment in the search. The path's raw CIGAR supplies chemistry-aware mismatches, gap opens and gap extensions (length minus one per gap run). Candidate cost is `M*mismatches + O*opens + E*extensions`, using `-M/-O/-E`; accepted conversions, including neutral conversions, are not mismatches. A converted mismatch is always a strict mismatch and the gap terms are the same, so a row's cost is never below its path's converted score: the stock cuts below rely on that bound. Window refinement with the existing chemistry matrix and global reward alignment (match +1, mismatch -3, gap open 5 plus gap length; neutral conversions score 0; ambiguity reward -1) remains only for mate rescue and `--known-snvs` candidate windows without a search path, whose refined CIGAR is accounted the same way. At alignment time original `.amb` intervals mask packed random fills to N before scoring/refinement, without rebuilding indexes. Raw counts and NM count either reference or query N as a mismatch even for N/N. MD reports original N and XM makes no call there. These rules are specific to `aln --meth`.

Different spans compete before collapsing a final locus (original contig, hypothesis, strand, normalized start). During search, each locus's canonical row is its minimum-cost path alignment (or refined alignment, for a window without a path), then the one with the fewest stock differences (so the difference ceiling taken from the stored rows does not depend on the order the search found them in; the finish recomputes the ceiling from the stored rows, and `meth_audit` checks that no ceiling the search applied was tighter), with deterministic conversion (TAPS/5base), site-allele and CIGAR/end ties (`aln_meth_row_better`). Known-SNV generator and main searches also preserve bounded higher-cost/fewer-difference alternatives. Final limits are established from canonical rows before selecting the cheapest eligible row per locus; these alternatives never add loci to best/ceiling/repeat accounting. The generator exports them as genomic paths, and main finish releases them after selection. Budget exhaustion makes the read incomplete rather than silently losing an eligible alternative. Ordinary searches without known SNVs keep their existing cost-first selection. X0 counts all best-cost loci. X1 counts all retained worse-cost loci through best cost plus `-M`, or all returned worse costs under `-N`, not just the next distinct cost. Primary selection, XA and stock `bwa_approx_mapQ` use these counts/costs, with the stock effective mismatch ceiling. Same-locus alternative windows do not inflate placement counts.

This is cost-ranking of each discovered path's alignment, as stock aln ranks hits by their path cost, not minimum-cost optimization over every CIGAR or a globally exhaustive search. Stock aln refines the selected hit afterwards with a fixed-reward output refinement; meth scores each discovered path before selection and outputs the stored path CIGAR. Chemistry-dependent width shadows do not prune original-reference competitors. For a row scored on its source search's indexed haplotype, converted path score is a lower bound on row cost. An ALT-credited row can cost less than its genomic REF-index path score: under `--known-snvs`, ALT-window candidates are scored before the main search starts, and finish-time audits check their source horizon and the applied ceiling and repeat stop. The search takes stock's cuts from the verified best cost `B` (`aln_meth_boundary`): the score cut `B+M` at any time, and stock's top-2 difference ceiling (from the stored rows at `B`) and `-R` stop once the best stratum is complete (`B` below the next entry's score). Without the cuts (`-N`, a negative penalty, or under `--known-snvs` a read that does not fit an ALT window: `len + max(0, max_gapo - 1) + max(0, max_gape) > KS_WINDOW_HALF` (160), `ks_fits_window`, with `max_gape` 6 unless `-e` is positive; 154 bases at the defaults) the search runs to its `-n`. Under `--meth-mapq conversion-blind` the search is `--meth-mapq scoring`'s: the cap only observes it, so every limit and every field but `MAPQ`/`YQ:i` is the same, except that under `--known-snvs` the `XV:Z` twin MAPQ can also differ. The mirror-free strata (`meth_blind_strata`, stock's selection on costs with the mirror cell free, top-2 ceiling on mirror-free differences under the cuts, as `collapsed` computes it) take each locus at its lowest mirror-free row (under the cuts, if that row is over the mirror-free ceiling and above the mirror-free best, its lowest one within the ceiling), from `occ` and the mirror table (`store_mirror_row`: every row with a mirror mismatch, before `store_row`'s filters, and under the cuts also each row a locus's `occ` row beats or replaces; it applies the read's limits mirror-free, keeps the best row per locus and, under the cuts, per mirror-free difference count, and under the cuts drops a row past the best + `M` mirror-free). Where the cuts first apply (`aln_meth_boundary`, `next` above `B`) `blind_note_need` decides whether the cuts can have pruned a row those strata need: rows below `next` are resolved under the read's own `-n`, so the mirror-free best `B_mf`, the fewest mirror-free differences `D_mf` at it and its loci are final; a needed row not yet resolved costs at most `B_mf + M` mirror-free with at most `min(-n, D_mf + 1)` differences. They are complete when `next` is past `B_mf + M`, on a `-R` stop when more than `-R` loci at `B_mf` are within their own ceiling, and otherwise when `min(-n, D_mf + 1)` is within the ceiling the search applies. A mirror-free run has its own `-R` stop (`blind_note_top2`): `B_mf` is at most `B`, so its best stratum is complete at that boundary or an earlier one (the first where `mf_best`, the mirror table's lowest mirror-free cost, or `B` is below `next`), and up to there it is the same search; if more than `-R` of its loci at `B_mf` are within its ceiling there, it stops, and unless the search stops at the same boundary or `next` is past `B_mf + M` the search goes on to rows that run never reaches: `blind_mf_stop` keeps the rows resolved there (a copy of `occ` and the mirror table, which stops there), `meth_blind_strata` takes the strata from them, and a hit at a locus they do not hold is marked `unreached` in `blind_alt`, so `aln_meth_blind_selected` leaves it out; if the search is then left incomplete (`flags`), the strata are incomplete. `meth_blind_strata` does not move a locus over the mirror-free ceiling to a costlier row within it for these strata: that run resolved every kept row before its ceiling applied. If not (`blind_incomplete`), the cap is 0 for the read and, in a pair, for both ends whether or not the pair goes through pairing; the shadow pairing does not run. The shadow pairing pairs only the hits within the mirror-free cut and ceiling (`aln_meth_blind_selected`) and the `blind_rows`, and runs whenever each end has at most `--max-occ` of those, even when an end's stock hits exceed it and the stock pairing does not run. Skipping pairing does not skip collapsed's mate rescue: each end's cap uses collapsed's post-rescue MAPQ where its placement matches the final genomic placement, and 0 otherwise.

Under positive `-e`, known-SNV second searches (main and ALT-window), and without `--meth` the first ALT-window search too (`BWA_MODE_KEEP_DIFF`, below), preserve their original discovery difference budget: stock also uses that budget to limit deletion extension, so tightening it could hide a longer deletion that still passes retention. The top-2 ceiling continues to filter retained rows and `-R` counts; the score cut still applies when cuts are enabled. Without `--meth`, the main search's first pass keeps stock's first-hit tightening, and a read a window contributes to is searched again on the main index when that tightened its budget, unless its `-R` stop still holds (below). Ordinary searches without known SNVs keep their prior discovery cuts.

Under `--known-snvs` a read's rows come from two searches, and the ceiling and `-R` are valid only for the final best. The ALT-window search runs first as a candidate generator (`aln_meth_boundary_gen`): the score cut, the ceiling the score cut implies (`(B+M)/min(M,O,E)` only when `BWA_MODE_GAPE` is set and that minimum is positive; no induced ceiling otherwise), and `-R` only once every row up to `B+M` is resolved, counting distinct genomic loci; it keeps canonical genomic rows and bounded eligible alternatives within `B+M`, not every candidate path, and records an exclusive horizon below which those representatives are complete. In CpG mode, synthetic window endpoints use their original same-contig neighbors for scoring; those masked flank codes are reconstructed before cache lookup, without changing indexed text or cache format. A missing or ambiguous neighbor, or a masked endpoint, cannot enable conversion. In CpG mode, only rows whose displayed spans cover their window's ALT site can set the generator best or occupy its loci: an off-span ALT can otherwise make a non-covering row artificially cheap by relabelling a terminal CpG, and that row can displace a legal covering candidate at the same start. Before it, a probe of the main search (`aln_meth_probe_batch`: the exact stratum, at most 32 verified rows) gives a read with such a row an upper bound `U` on its final best, and the window search starts from a seed (`cap_best`, `ks_meth_window_seed`), so it stops at the seed plus `M`. A window differs from the reference in one column, so a row costs at most `M` more there than on the reference. A complete main search proposes its own reference rows, and a row credited an ALT costs the same in its window, at most `B+M <= U+M`; but a main search that stops on `-R` keeps only the rows it has, and both paired-end pairing and single-end XA output use all of them within `B+M`, which a window holds at up to `U+2M`. Every bounded read therefore takes `U+M` as the seed, so its window search stops at `U+2M`; a window row above that gives no row the read retains (`ks_meth_window_seed`). The bounded search does less work, so it can finish within `-m` where an unbounded one runs out and leaves the read incomplete; a read whose own search runs out of `-m` before it finishes its exact stratum can end with a best above `U`, so it is incomplete either way and the bound can change the placement it reports. The probe's own work is reported at `-v 4` on a separate `--known-snvs probe` line. Reads with no probe row, reads that do not fit an ALT window (`ks_fits_window`), which can cover a site outside its window, and every read under `--meth-context cpg`, where an ALT can relabel its neighbour's CpG, run unbounded (`ks_meth_search` runs no probe under CpG, and none for a batch with no read that fits a window); under `-N` or a negative penalty there is no probe and no bound (`aln_meth_takes_cuts`). `ks_meth_search` runs the probe and both searches for every path (single end, paired end and both twin paths). The main search scores those rows when its job starts (`aln_meth_score_extras`), so its cuts start from them. Every row over a site is scored on the reference and once per site allele with only that ALT in place (`score_row_sites`); a candidate whose path cannot be recovered is realigned by the window DP instead (`resolve_one`), and `-k` applies to that alignment's seed differences, counted as a path's are (`realigned_seed_diffs`), while mate rescue ignores `-k` as stock does; and a locus keeps its best row in one order: cost, differences, conversions under TAPS/5base, the reference, then the lower site key (`aln_meth_row_better`). At finish, `meth_audit` checks the window horizon against the retained costs (strictly above `B+M` even after an `-R` stop, since preloaded candidates can remain at that stop or beyond it; any finite horizon fails under `-N` or for a read with no retained row), the applied ceiling against the final one, and an `-R` stop against the final best count; the horizon check runs even when the main search already has a limit flag, while the ceiling and `-R` checks apply only to an otherwise complete main result. A failing read is incomplete under `--known-snvs` (without the TAPS/5base conversion tie-break) and only counted (`-v 4`) otherwise. A horizon failure adds the window search's flags, or `ALN_METH_BIND_BEST` when it has none, without clearing existing main-search flags; a ceiling-only or repeat-only failure uses `ALN_METH_BIND_BEST`. With a retained row and without `-N`, a horizon strictly above `B+M` passes only the horizon check; the other audit checks and causes of incompleteness still apply. Duplicate reads share a main search only with equal window rows (blind ones included), horizon, flags and blind-partial state, and a copy of a window search takes all its rows. The cuts rest on every placement over a site lying inside that site's window, so the main search takes them only for a read that fits one. Fit uses the requested gap limits before the batch discovery clamp; the same read's fit eligibility does not depend on longer reads sharing its batch. Without `--meth`, the ALT-window search takes the user's cuts (`ks_window_opt`) like the main search, and `ks_merge` runs either search again when its own cuts (taken at its first hit) were tighter (`ks_cuts_too_tight`, `ks_research`). Under positive `-e` without `-N` the window search keeps the read's full difference budget on its first hit (`BWA_MODE_KEEP_DIFF`, decided by `ks_window_keeps_diff`, which `ks_cuts_too_tight` reads too and which is false under `-N`, where no search takes a ceiling and the merge keeps every hit within `-n`; it still takes its score cut and `-R` stop, but its `-R` count can include best-score rows past the ceiling), as the `--meth` searches do under `--known-snvs`, because that budget also bounds deletion extension and the merge counts a longer deletion as one difference; the merged ceiling filters retention, but its rows beyond that ceiling still count toward the 256-locus cap (`ks_window_hits`) and toward `-m`. The main search's first pass keeps stock's first-hit tightening, so under positive `-e` it can miss a deletion that ceiling cut short. So under positive `-e`, without `-N`, `ks_merge` searches the main index again (`ks_research`) for a read a window contributes to whenever the main search's first hit took a ceiling below the read's `-n`, unless the main search ended on its `-R` stop and the merged best still has more than `-R` loci (`r_stop_holds`: only that stratum is kept, so the search could add only best-score deletions, and `ks_research` takes no `-R` stop, so it could reach `-m` or the 256-locus cap and leave a credited read incomplete); the reference search then runs with the same difference budget as the ALT-window searches (the first window search, or its second after an `-R` stop), and the merged cuts still decide retention (without `-N`, with more than `-R` loci at the merged best only that stratum is kept). The same budget is not the same reach: it bounds a deletion's extension only where the partial match has at least `-d` occurrences in the index searched (`gap_job_step`), so the much smaller window index can extend a deletion past the budget where the main index cannot. If that rule alone ran the second search and the windows then add nothing to it, the read is `KS_SAME` (stock record); the other rules below keep a read credited in that case. So a site among a deletion's deleted bases, which counts as covered (a row whose reference span holds a site covers it), no longer adds that deletion on its own: the second main search finds it at the same cost. Under positive `-e` without the user's `-N` the second searches set `BWA_MODE_KEEP_DIFF` too (inert for the ceiling, since `ks_research` sets `NONSTOP`), and in every `BWA_MODE_KEEP_DIFF` search a hit past the search's own top-2 ceiling (its first hit's differences + 1), which a stock search would not report, does not shadow its rows (`gap_shadow`) and makes a later gapped hit at its SA interval a duplicate only if it has no more differences (`gap_job_hit`): both stock rules assume the earlier hit is kept, and the merged ceiling can drop it. A hit within the search's own ceiling keeps stock's rules, so two alignments ending at the same reference base are reported once when the merge could keep both. The guarantee is relative to the search's own ceiling, which is all it knows: where the merged ceiling is tighter, a hit between the two (the first hit can be one) still hides what stock's rules let it hide. Stock first passes, every default-`-e` search and every search under `-N` are unchanged. The window search is checked first: its ceiling below the merged one (never under positive `-e`), an own best below the merged best (a row running from one window into the next, which the merge drops), or any `-R` stop within the merged best plus `M`, since its `-R` counts a locus once per window holding it. Its second search's covering hits join the first's (the merge keeps the lower cost per locus), its rows are held to the 256-locus cap on their own, and the merged cuts are recomputed before the main search is checked. Every rerun, on either index (including the main search's rerun for the positive `-e` deletion bound), and the first ALT-window search (not the main search's first pass) under positive `-e` (`BWA_MODE_KEEP_DIFF`) keep the original discovery difference budget, which stock also uses to limit deletion extension under positive `-e`; reruns also use the merged score cut (none under `-N`) and no `-R` stop; the merged difference ceiling filters retention only. For the main search, final cuts are recomputed over qualifying original and recovered hits before per-locus merging, and the merge counts `-R` on distinct loci. A contributing tied window best can tighten the ceiling and remove the loci that justified an original `-R` stop. If retained distinct best loci no longer exceed `-R` and worse scores remain inside the merged window, a read not already stopped at `-m` is searched again under the same recovery rules. A second search that reaches `-m`, or whose rows (on either index) exceed the 256-locus cap, leaves the read incomplete (stock result), and a read (or a paired-end twin pair) whose genomic or ALT-window search already stopped at `-m` is not searched again on either index (`stopped`); a single-end twin such a search stopped is not placed at all. Under `-N`, a merge that adds or improves a locus keeps every hit within `-n` and does not trim to `-R`, so a main-search `-R` stop (`-N -R k`) triggers the second search even when the ALT ties the read's existing best, with no score cut; the window search takes no `-R` stop under `-N`, so it is never searched again. If no window adds a locus or improves its cost, the stock result is unchanged and no second search is spent on a same-locus REF/ALT tie or a worse duplicate. Under `--meth-mapq conversion-blind` the ALT-window search keeps its mirror table and `ks_meth_candidates` hands its rows on as blind-only candidates, which the main search scores with the others before its first step, for the mirror table alone (a blind candidate does not claim its window, so the search still scores a window it reaches along the same path as a genomic row). The mirror table keeps representatives per locus and, when cuts are enabled, per mirror-free difference count, not every path. For a path on the same ALT haplotype indexed by the generator, converted path score does not exceed mirror-free cost, so the generator's score cut and induced ceiling cannot remove a row with mirror-free cost at most its `B+M`. A seeded search's `B` starts at its seed, which is at least the final best and so at least `B_mf`. Finish records the source horizon even without an `-R` stop; the window search's blind-partial state reaches the read through its extras. `meth_blind_strata` needs window rows up to `B_mf+M` (even after a genomic or mirror-free `-R` stop; any cost under `-N`), the rule `meth_audit` applies to the genomic rows (`meth_audit_need`): a horizon at or below the highest required cost leaves the strata unknown (`blind_incomplete`, cap 0). A read the audit flags is treated as a search-flagged one: after a mirror-free `-R` stop its strata are unknown. Primary and XA output use the stored winning alignment without a second refinement. Counts/cost and the stored reward include raw terminal gaps; display converts terminal insertions to soft clips and removes terminal deletions with coordinate adjustment. MD/NM/XM describe that normalized display alignment, so its NM can differ from raw ranking counts.

The total per-read SA lookup budget is `p_best + p_second` (4596 by default), not separate rank-dependent budgets. A read's lookups are counted per batch of rows looked up for one hit, even past a CIGAR stop on those rows. Before scoring any parked read, a flush looks up in one `bwt_sa_batch` call the fresh rows of every parked read that is neither stopped nor verified with certificates (`plan_flush`): the rows of the intervals its pending hits reach that are not yet resolved, each interval once, up to the flush's own limit (`flush_limit`). A read whose pending intervals are all resolved contributes none, and when no read has fresh rows that batch call is skipped (a certificate read looks up its own rows as it verifies them). Each read then scores its hits in order and counts the rows of each hit it reaches, so rows planned for hits past a CIGAR stop are looked up but not counted, and the per-read lookup counts and the output are those of a flush that looks up each hit's rows in turn. A single-end read verified with saturation certificates uses `aln_meth_cert_cap()` instead: `cert_budget` when `--meth-cert-budget` sets it (1-65536), otherwise the same `p_best + p_second`; that budget alone bounds its lookups. Repeated interval/span proposals and exact windows are deduplicated. Lookup or `-m` exhaustion marks a result incomplete: retain the best-known placement if one exists, classify it as repeat with MAPQ 0, and omit exact X0/X1/XA claims. Cumulative candidate CIGAR bytes are capped at 64 MiB per read, conservatively bounding retention even when a locus is replaced. A candidate that would exceed this cap stops that read's search and marks it incomplete in the same way (`ALN_METH_BIND_CIGAR`); a read with no retained placement stays unmapped, and later reads continue normally. The realignment wrapper separately guards its active allocation estimate. Invalid results and other resource failures are fatal, not skipped competitors. A refined window whose counts do not fit a record (more than 255 mismatches, gap opens or gap extensions) is dropped; when its cost is within the retained window (best cost plus `-M`, or any cost under `-N`) the read is marked incomplete as above. A candidate window longer than 65535 bases, which only a 65535-base read with a deletion produces and the realigner cannot evaluate, is dropped the same way with cost 0 as its bound, so the read is always marked incomplete. A read `-`, which aln reads as code 5 (upstream's table, kept for stock parity), is refined and printed as `N` under `--meth`; stock records still print it as upstream does. An XA alternative whose edit distance exceeds the legacy 8-bit field drops the XA tag for that read; the primary is unaffected.

MAPQ reuses stock aln's heuristic, not a new reward-gap probability model. Known best-cost ties have MAPQ 0; explicit lookup/work-incomplete reads always have MAPQ 0. No stronger search-completeness or calibration guarantee than stock is implied. Paired-end meth uses stock sampe cost-based pairing and MAPQ on retained original-reference loci, with selected CIGAR/count/hypothesis ownership preserved. Each end may pair on all retained distinct loci up to the fused `--max-occ` limit (sampe `-o`), provided neither end has lookup/work cutoff flags. This is completeness within configured discovery and retained stock cost strata, not exhaustive genomic discovery. Explicit incomplete ends keep best-known repeat output and are not promoted by pairing/rescue. Both paths share paired batch/error handling and the same insert-size inference policy, parameterized by original reference length. Under `--meth-context cpg`, private original-reference windows use the shared seven-symbol CpG labels with true contig flanks and original ambiguity-run masking. Candidate and rescue global refinement uses exact full-band scalar fallback, not the five-symbol certificate or SIMD global path. Shared option validation requires TAPS/5base and non-collapsed scoring. TAPS/5base neutral first compares raw-CIGAR conversion counts within equal-cost windows at a locus and then splits equal minimum-cost loci by the fewest conversions. Displaced loci move from X0 to X1. Independent per-read draws select among the remaining best loci, and stock MAPQ is capped at `min(60, 6 * nearest extra conversions)`. Unchanged ends retain the ceiling through pairing/rescue. Stock pairing-moved ends reset seQ and use pairing confidence instead. Incomplete results never split or gain confidence.

The manual stock instruction gate requires both group and batch drivers and at least four compared functions. Missing symbols, empty disassembly and tool failures are errors. Build the positive control with `make EXTRA_CXXFLAGS=-DALN_DISASM_POSITIVE_CONTROL` and require a difference. This local gate is not CI coverage or cross-platform/LTO validation.

Lookup-cap rescue is placement-only. A cutoff-free mate with at most 255 best-cost loci supplies contig-clipped windows, cached by exact identity. End-to-end raw-CIGAR cost must not exceed the end's known best cost. Candidate pair scores and neutral conversion counts select a deterministic owned alignment. Omitted genomic competitors still force the rescued end to MAPQ 0 and suppress exact strata/XA. Neither end is marked proper solely by this rescue. An unchanged unique anchor retains its confidence, including the neutral guard; moved or tied anchors have MAPQ 0. The historical ceiling of 15 is not a confidence floor and supplies no calibration evidence for this path.
