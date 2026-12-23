# Testing bwa-mem3

bwa-mem3 tests are organized into three categories — **unit**, **integration**, and **regression** — each with its own build target, CI scope, and runtime cost.

| Category       | Binary / runner                    | Fixtures                                     | CI scope                             |
|----------------|------------------------------------|----------------------------------------------|--------------------------------------|
| **unit**       | `test/bwa_mem3_tests_unit`         | None. All inputs synthetic (scratch files a case generates itself are allowed). | Every matrix row                     |
| **integration**| `test/bwa_mem3_tests_integration`  | Small committed FASTAs / FMI under `test/fixtures/` | SSE4.1, AVX2, ARM64 Linux, macOS ARM |
| **regression** | `test/regression/*.sh`             | Committed phiX in `test/fixtures/`; chr22 downloaded by CI, reads simulated by holodeck; bwa for the parity diffs | Canonical AVX2 row, except `chr22_parity.sh` (every row), `mem_cli_basics.sh`, `mem_io_cli.sh`, `mem_seed_cli.sh`, `mem_extend_cli.sh` and `mem_pair_cli.sh` (also Linux ARM64) and the source-only lints (own jobs) |

Design rationale: see the internal test framework design spec (not committed).

## Running tests locally

All commands run from the repo root unless noted.

### Build everything

```bash
make                                      # builds bwa-mem3 binary
make -C test -j$(nproc 2>/dev/null || sysctl -n hw.ncpu)   # builds framework + both doctest binaries + legacy integration binaries
```

The doctest binaries link `libbwa.a` with the decompression libraries the aligner links: htslib's static dependencies, and the two the default FASTQ reader (`src/fast_reader.c`) uses, zlib-ng to inflate plain gzip (the vendored `ext/zlib-ng/build/libz-ng.a`, or the host's `-lz-ng` with `ZLIBNG_USE_VENDORED=0`) and libdeflate to decode BGZF blocks. A unit test can therefore call the reader directly (`bseq_read_fast`, `fr_fastq_next`).

### Run unit tests

```bash
./test/bwa_mem3_tests_unit                # run all unit tests
./test/bwa_mem3_tests_unit --list-test-cases
./test/bwa_mem3_tests_unit --test-case="*kswv*"
./test/bwa_mem3_tests_unit --test-suite="unit/kswv"
./test/bwa_mem3_tests_unit --test-suite-exclude=slow
./test/bwa_mem3_tests_unit --success      # also print passing assertions
./test/bwa_mem3_tests_unit --reporters=junit --out=unit-results.xml
./test/bwa_mem3_tests_unit --help         # full doctest flag list
bash test/run_unit_shards.sh ./test/bwa_mem3_tests_unit   # run as one concurrent shard per CPU (what CI does)
```

### Run unit tests under AddressSanitizer

`ASAN=1` builds `libbwa.a` with AddressSanitizer, and the doctest binaries are then compiled and linked with `-fsanitize=address` too:

```bash
make ASAN=1 test-binaries                 # add the row's arch= (e.g. arch=avx2) to match a CI build
ASAN_OPTIONS=exitcode=86 ./test/bwa_mem3_tests_unit --source-file-exclude='*test_bam_rec_scratch.cpp' --test-case-exclude='LoggedStderr*'
ASAN_OPTIONS=exitcode=86:allocator_may_return_null=1 ./test/bwa_mem3_tests_unit --source-file='*test_bam_rec_scratch.cpp'
```

CI runs these two commands (the first through `test/run_unit_shards.sh`) in the `Unit suite (ASAN)` step of `rebuild-variants`. `test_bam_rec_scratch.cpp` requests a `SIZE_MAX` allocation on purpose to check the overflow guard, which AddressSanitizer aborts on unless `allocator_may_return_null=1`, so only that file runs with it. `exitcode=86` keeps a memory error inside a death test's forked child from exiting with status 1, which the death tests that expect `err_fatal`'s `EXIT_FAILURE` would accept. LeakSanitizer stays on: a test that allocates must free what it allocates. A death test's forked child skips LeakSanitizer at its exit (`test/framework/run_in_child.h`), since a body that ends the process on purpose leaves its allocations behind; that also skips any exit handler the runner registered before the fork, so the test of one such handler (`LoggedStderr`, TempIndex's log replay) is left out of the asan run.

The `run_in_child` leaking-exit case runs only under glibc AddressSanitizer. It first forks an unprotected leak canary and requires a real LeakSanitizer report (its exit status is not checked, since `ASAN_OPTIONS=exitcode` sets it), then requires the protected child to preserve `exit(37)`. Disabling leak detection makes this case fail, not skip. macOS and non-ASAN runs explicitly report this platform gap. Run `LoggedStderr*` in an ordinary build; its ASAN exclusion does not replace that coverage.

### Private shared-memory fixtures

`seed_jump_table_test` compiles the real staging implementation with per-run private registry, lock and segment names. It never stages into or destroys the host registry. Its portable cleanup, malformed/unreadable registry, bounded read-after-lock synchronization, two-owned-segment removal and unexpected-stage-error checks also run with `./test/seed_jump_table_test --fixtures-only`, without index data. Cleanup preserves unrelated registered indices and segments. Each complete IPC namespace is acquired exclusively before use; partial acquisition rolls back only owned objects. The test-only open adapter supplies the stager with the exclusively reserved index descriptor without releasing its name; packing and attach still execute the real implementation. Exactly one process owns each name from its exclusive creation to its unlink, and ownership never crosses `fork`: a non-owner `remove()` exits with a distinct status, and in a non-owner process the real implementation's unlink of an owned name is a no-op. The fatal-capable disk loads run before the main namespace is reserved, so a missing or truncated index exits owning nothing; the reserved names are printed to stderr so a crash after reservation can be traced. Staging runs in a child so its fatal exits retain their diagnostic and failure status in the owner, which cleans up, including from an exit handler on a plain `exit()`. Full runs accept suffix-only index prefixes: only the parent directory must resolve, not an unsuffixed FASTA file.

Real staging/attach checks require Linux POSIX shared memory. A checked missing control-mapping prerequisite produces SKIP; an error after that check, including second-index staging, produces ERROR/FAIL with the staging diagnostic. On other platforms, portable checks still run but do not establish native Linux staging correctness. The facade no-table contract runs regardless of whether loading uses disk or an already-staged private segment.

`shm_lock_destroy_test` compiles `src/bwa_shm.cpp` with private registry, lock and segment names too. It checks destroy (including that it waits for the stager lock before walking the registry, proceeds without a lock that stays held, leaves a lock it unlinked taken so that a stager waiting on it and one that starts afterwards never hold the lock together, and that a second destroy waiting on the lock moves to the new one instead of waiting out its timeout), and the registry guard described below, including its refusal of malformed registries. Pass `destroy` or `registry-guard` to run one check. A regression that leaves a thread waiting on the lock fails within 2 s instead of hanging.

`shm_stage_test <indexed-prefix>` also compiles `src/bwa_shm.cpp` with private names, and stages the index in forked children. It checks that the stager lock is free while a stage packs (a second stage of the same basename waits for it, holding no lock, then succeeds; attach falls back; `shm -l` shows `incomplete`), that a stage killed mid-pack is reclaimed by the next stage, that a failed pack removes its entry and segment, that `shm -d` during a stage makes it fail cleanly, that a waiting stage gives up at its deadline, that a foreign or truncated segment is refused (`shm -l` shows `unusable`), that the free-space preflight reserves only the unwritten part of other in-progress stages (and refuses a stage only when not even the index without its seed jump table fits), that restaging a complete index is a no-op, that restaging one with `-u` succeeds only when it holds that suffix-array sample rate or the one the stage would give it, leaves it as it was either way, and needs neither the stager lock nor a writable registry, that what an older release staged under upstream bwa's names (with the header version that release wrote) is listed by `shm -l` and warned of by a load, a stage and `shm -d`, that `shm -d` leaves it, bwa's own segments, their registry and the old lock as they are and exits 0, that an old segment or registry that cannot be read is warned of once, that a load reading the packed reference declines a stage without one (a seed-only stage) while a load without it attaches it, and that the section checks applied to a 1 GB index know each checkpoint layout (default, `--compact-occ`, `--low-memory`: each packed layout passes, and fails when its header names another layout, any FM-index section its load reads is missing or mis-sized, or a low-memory index's text-sampled SA does not mark the sentinel row with value 0, or its FM-index rows are not `2 * l_pac + 1` of its BNS reference; the text-sampled SA alignment cases run on a copy with padding inserted before the moved section, so they do not depend on the fixture leaving any; on packed buffers, so it needs no System V segment). Its `h` cases cover `shm --huge-pages` with ordinary System V segments standing in for 1 GB ones, so they run on every platform: the stub and its segment, the reclaim of a killed stage and of a stub whose segment was removed, that only the segment a stub's own stage created is ever removed (including one that may not be inspected, and one whose creator was in another PID namespace), the rollback of a failed stage (including one whose segment could not be created because another index of the same process holds its key), the refusals (AMD x86, `kernel.shm_rmid_forced` set or unreadable, not Linux), a segment that cannot be removed, a header that cannot be read, a segment whose unlink fails, a `shm -d` that cannot take the stager lock while a 1 GB stage is in progress (it keeps that stub and the lock, and leaves the registry unrewritten), a restage that refuses a stub from another PID namespace, a pack killed by SIGBUS (it removes its segment), that a case's teardown removes only the segments it recorded, what attach validates (and that `shm -l` and a stage judge a segment the same way), the preflight (in whole tmpfs pages), the command line, that `shm -d` leaves an older release's 1 GB stage (its stub and its segment), and 1 GB stages of the `--compact-occ` and `--low-memory` layouts (the stub records the checkpoint layout and whole pages of that layout's size, a load of that layout attaches it, and a restage in another layout is refused). On a Linux host where `kernel.shm_rmid_forced` is 1, or cannot be read, those cases print `SKIP:` (the `h` cases, `hp` included, need it to read 0), and `test/run_unit_tests.sh` reports each `SKIP:` line as a skip beside the test's `OK`. Each child runs under `alarm()`, so a regression fails instead of hanging. It clears `BWA3_BWTSEED_JUMP` first: its cases size their stages for the default seed jump table depth.

`shm_seed_jump_test <indexed-prefix>` compiles `src/bwa_shm.cpp` with private names, in one process (no forks), and counts failed checks instead of aborting (an exception is reported and counted as a failure once the case that threw has removed its private segment, registry and lock). It covers the seed jump table staged in a segment (the `SEED_JUMP` section): an attached run takes its table from the section (a changed staged entry shows up in its table), copied in several 2 MB pieces on one thread and on more than one when four are asked for (a test seam reports how many threads ran the copy), or read in place (a test hook supplies the huge-page verdict, so both paths run on every host); a shallower run takes the staged first levels and a deeper one builds its own (entry for entry the table a disk load builds at that depth); each corruption of the section's header (tag, entry size, depth below the wanted, above the maximum, negative or wrapping as an `int`, entry count, section size, reference length) makes the attach build its own table instead; a section at an offset that is not a multiple of 64 bytes (where the packer never puts one) is no table: the attach builds its own, an unfilled tag there does not hold the stage open, and the stager does not fill it; while the table is unfilled the stage counts as in progress (its unwritten bytes reserved by the preflight) and, once its stager is dead, as interrupted, so the next stage reclaims and restages it, while any other tag (the table's, another entry layout's, or `ABSENT`) is a finished stage whether its stager lives or not; a fill that cannot run marks the section `ABSENT`, and that stage is kept; a fill that throws (each allocation a pack makes on the stager's thread fails in turn, through a test `operator new`, and at least one pack must fail inside the table fill, its index header published and its table tag still 0) fails the pack and leaves the stager's buffer mapped (probed as the pack returns), its view of the segment never unmapping or freeing it; and a stage whose `/dev/shm` space, or 1 GB pages (an ordinary System V segment standing in, its creation failing with `ENOMEM` past a page count), fits the index but not the table stages the index alone with a warning, with its registry entry (and 1 GB stub) sized for the index alone; so does a 1 GB stage whose pages are all reserved but whose table page is refused when it is faulted in (a hugetlb cgroup limit, charged at fault time; a test hook refuses `MADV_POPULATE_WRITE` past a byte count, once with `ENOMEM` and once with `EFAULT`), and one refused even the index's pages is undone (Linux only: elsewhere that case prints `SKIP:`); and `shm -d` removes a POSIX index whose seed jump probe cannot map its section table (a test hook fails those mappings), which the status probe still lists as unusable. The `/dev/shm` boundaries are exact: free space of the index with its table stages both, of the index alone falls back, one byte less is refused; a 1 GB pool short of even the index's pages undoes the stage. On 1 GB pages the fallback is checked in each checkpoint layout (default, `--compact-occ` and `--low-memory`: the stub records the layout and the smaller size, and a run of that layout attaches it and builds its own table), with the stage state as well (a stub not yet complete is staging while its stager lives and, once it is dead, listed `incomplete` and reclaimed by the next stage, this time with the table), and a stage that would save no page by leaving the table out fails, staging nothing. The 1 GB cases print `SKIP:` (counted in the summary line, and reported as a skip by `test/run_unit_tests.sh`) where `kernel.shm_rmid_forced` is 1 or cannot be read on Linux, or where a System V segment of the stand-in's size cannot be created and attached (probed first, outside the stager); once that probe succeeds, a stand-in stage that fails is a failure. The index prefix argument need not name a file (only its `.ann`, `.amb`, `.pac` and `.bwt.2bit.64` sidecars must exist).

`shm_seed_jump_test` teardown uses nonallocating ownership-checked cleanup, including when unwinding after an allocation failure. Its cleanup regressions cover a borrowed name, changed ownership, and a failed System V removal: a removal failure must retain the stub, registry and lock for retry rather than orphan the segment. The unwind check's rescue removes only the index name, registry and lock its case acquired, never a name that was already there. A case that edits a 1 GB stub's magic or stager PID puts them back through its own mapping if it unwinds before the restage that reclaims the stub, so the fixture cleanup can still prove ownership. Explicit `shm -d` assertions still exercise the production destroy path.

`shm_fallback_layout_test` takes no arguments and builds its own synthetic index, including the low-memory sidecar. It compares fallback directories and retained payloads with an independently packed depth-zero layout in default, compact and low-memory modes. Annotation padding places the index-only layout below, at and above a 4 KiB boundary; exact-fit fallback must succeed, one page below the rounded minimum must fail, and a full layout that fits must retain its filled seed table. Ordinary System V segments with a 4 KiB page unit exercise the huge-page allocation fallback without a configured huge-page pool. A huge stub with a wrong field stops inspection before its System V segment is looked up or attached. Successful stages must publish the expected header version and checkpoint layout, attach through the normal reader API, and carry independently checked completion metadata when the table is retained. System V staging cases check the real persistence setting; each System V case checks creation/attachment capability for its required size. Unavailable prerequisites produce counted `SKIP:` diagnostics without disabling POSIX/layout checks. The prefault `ENOMEM` and `EFAULT` fallbacks run on Linux only and report skips elsewhere. The test runs through both `make test` and `test/run_unit_tests.sh`, using private IPC names; the indexed runner also reports its skips.

`test/run_unit_tests.sh` requires the final completion summary before reporting these standalone tests as `OK`, rejects empty or incomplete output and failed-check summaries even after exit zero, and reports zero-executed-check runs as skips. Optional shared-memory, reference-diff and methylation-sidecar tests use their own completion markers: prerequisite-only skips remain skips, while completed runs retain `OK` alongside every namespaced optional-leg skip reason. `test/run_unit_tests_selftest.sh` checks exact child output, wrapper verdicts and exit statuses with controlled children; it runs in CI and `make test` without building an index.

`shm_span_alloc_test <indexed-prefix>` uses the private seed-table fixture and compiles its own `FMI_search.cpp` with a targeted allocation-failure adapter. A tiny forced-wide compact index exercises span-base allocation while filling the staged table: allocation failure must return an error, remove the segment and registry entry, and allow an immediate retry. A separate child verifies that an ordinary reader retains its fatal allocation behavior.

`shm_stage_test` also checks that an unreadable seed-table directory or tag keeps its unwritten capacity reserved, and that an unreadable segment header on either sample keeps the full registered size reserved. Before omitting the optional table or rejecting the index because active reservations leave too little room, staging samples reservations and then free space once more, in that order. The tests cover a fill completing between samples with unchanged or reduced free space, a fill that remains active, and failure of the second free-space probe both before and after the other fill completes. A successful retry uses the new free-space observation; a failed retry keeps the first valid conservative result, without combining stale free space with a newer reservation count. Full-retention cases check the attached `SEED_JUMP` directory entry and its completion tag, not just the index header and segment size.

`shm_thp_advise_test <indexed-prefix>` compiles `src/bwa_shm.cpp` with private names as well, and checks that the stager's and the attached mapping of a staged segment are advised `MADV_HUGEPAGE`.

### Tests that use the host shared-memory registry

`shm_pack_round_trip_test`, `shm_round_trip_test.sh`, `shm_meth_test.sh`, `shm_compact_occ_test.sh` (staging with `--compact-occ`, and attaching either layout), `shm_staged_identity_test.sh` (a staged index is not attached, nor reported as staged, for another index of its basename: another length, base composition, contig name, length, description or ALT flag, or one complemented base, which only the sampled suffix-array rows show; it is attached for an identical copy, touched files, a copy rewritten by `re-sa`, a copy whose `.ann` cannot be read, a copy whose `.alt` cannot be read (ALT flags not compared), a prefix with no files, and under a `shm -u` stage; a `.bwt.2bit.64` cut short, missing the last byte of its SA-rate tag, or holding a base count out of range is not attached) and `shm_hugepage_warn_test.sh` (the Linux small-pages warning, against the host's `/dev/shm` mount) stage into the host registry and run the global destroy (`bwa-mem3 shm -d`), which drops every index this bwa-mem3 has staged on the host. Each one first reads the registry and leaves it untouched unless it is empty or lists only the basenames that test stages itself. Otherwise `shm_pack_round_trip_test` fails, and the others print `SKIP:` and exit 0. The C++ tests use `bwa_tests::shm_registry_holds_only` (`test/framework/shm_registry_guard.h`). The shell tests source `test/framework/shm_registry_guard.sh`, which reads the registry with `bwa-mem3 shm -l` only and treats a failing `shm -l` as a foreign registry. `shm_lock_destroy_test registry-guard` checks the C++ predicate against a private registry. A new test that runs the global destroy must call one of these guards before its first destroy. The destroy never touches upstream bwa's indices, nor one that an earlier bwa-mem3 release staged under bwa's names; `shm -l` lists the latter (`old-name`), so the shell tests skip on such a host although it is not at risk. A test that compiles `src/bwa_shm.cpp` with private names also includes `test/framework/shm_no_legacy_names.h`, or it would read the host's `/bwactl` (`shm_stage_test` sets private old names, and `seed_jump_table_test` refuses to open any name but its own).

### Real 1 GB hugetlb mapping

On Linux, `unit/huge_pages` maps the occurrence table on a real 1 GB page (`BWAMEM_HUGETLB_ON_ANY_SIZE`) only when `BWA_TEST_HUGETLB_POOL=1` is set and the host's 1 GB pool has a free page; it then also checks that freeing the index unmaps the page. Otherwise that case does not run, and the test prints a `SKIP:` message saying why. On other platforms, including macOS, no 1 GB mapping can succeed, so the `BWAMEM_HUGETLB_ON_ANY_SIZE` case always runs, whether or not the variable is set, and checks the fallback instead; it prints no `SKIP:` message.

To run it on a Linux host, use a page that is already free in the 1 GB pool when there is one, and leave the pool's size alone:

```bash
pool=/sys/kernel/mm/hugepages/hugepages-1048576kB
cat $pool/free_hugepages   # must read 1 or more
BWA_TEST_HUGETLB_POOL=1 ./test/bwa_mem3_tests_unit -ts=unit/huge_pages
```

Resizing the pool takes pages from, or gives them back to, every workload on the host, so reserve a page only on a host you have to yourself, and put the pool back to its starting size afterwards:

```bash
start=$(cat $pool/nr_hugepages)
echo $((start + 1)) | sudo tee $pool/nr_hugepages
# ... check free_hugepages and run the test as above ...
echo $start | sudo tee $pool/nr_hugepages
```

`shm_stage_test` has one case on real 1 GB pages as well (`hp`). It runs only on Linux where `kernel.shm_rmid_forced` reads 0 (if it is 1 or cannot be read, every `h` case is skipped, this one included), when `BWA_TEST_HUGETLB_POOL` is `1` or `exclusive`, the host's 1 GB pool has a free page, and the user may create a hugetlb System V segment (`CAP_IPC_LOCK`, or `vm.hugetlb_shm_group` set to one of the user's groups); otherwise it prints a `SKIP:` message saying which of these is missing. It stages on a real 1 GB page and checks that the attached index is mapped on it, that the attached run reads the staged seed jump table in place from it, and that its segment is removed by `shm -d` and by the reclaim of a killed stage; it then stages the `--compact-occ` and `--low-memory` layouts there too, checking that each is mapped on the page and removed by `shm -d` (the killed-stage reclaim is checked for the default layout only). With `exclusive` it also checks that the page returns to the pool each time; the pool's counts are host-wide, so set that only on a host you have to yourself, where nothing else takes or releases 1 GB pages during the run. `test/run_unit_tests.sh` runs `shm_stage_test` without the variable (`make test` does not run it at all, since it needs an index), so run this case by hand. The test needs the index files of its fixture, which a fresh checkout does not have:

```bash
make bwa-mem3 shm_stage_test
./bwa-mem3 index test/fixtures/phix.fa      # once: writes the index files next to it
# Unless the user has CAP_IPC_LOCK or is already in the group the host names
# (sysctl -n vm.hugetlb_shm_group), let the user's group create the segment, and
# put the host's setting back afterwards: other users may depend on it.
old_group=$(sysctl -n vm.hugetlb_shm_group)
sudo sysctl vm.hugetlb_shm_group=$(id -g)
BWA_TEST_HUGETLB_POOL=exclusive ./shm_stage_test test/fixtures/phix.fa   # or =1 on a shared host
sudo sysctl vm.hugetlb_shm_group=$old_group
```

On a shared host, changing `vm.hugetlb_shm_group` takes the permission away from the group it named until it is restored, so prefer a user that already has `CAP_IPC_LOCK` or is in that group.

A runtime reservation can fail on a host whose memory is fragmented; a boot-time pool (`hugepagesz=1G hugepages=N` on the kernel command line) does not. CI reserves one page on the canonical x86 row and warns, rather than fails, when the runner cannot provide one. That covers a one-page mapping of a test-sized index only: a multi-page (production-sized) mapping and its multi-threaded prefault, arm64, and multi-socket (NUMA) hosts are not covered in CI and are checked before a release (see the release checklist).

### A contig longer than `INT32_MAX` bases

`unit/bns_contig_len` checks the refusal on every run: it lowers the limit through `bns_set_max_contig_len_for_test`, so `bns_fasta2bntseq` and `index` (plain, `--meth`, `--meth --meth-only`) each meet a too-long contig of a few bases, including one that appears only when `--meth` reads the FASTA a second time to write the seed FASTA. `integration/bns_large_contig`, in the integration binary, reads real 2^31-base contigs, through a pipe, so nothing large is written to disk; it runs only when `BWA_TEST_LARGE_CONTIG=1` is set and otherwise prints a `SKIP:` message. The FASTA reader holds the contig whole: each of its two cases peaked at 2.15 GB of resident memory and took 2-3 s on an Apple M1 Max (arm64). CI runs it on the canonical x86 row.

```bash
BWA_TEST_LARGE_CONTIG=1 ./test/bwa_mem3_tests_integration -ts=integration/bns_large_contig
```

### Run integration tests

```bash
./test/bwa_mem3_tests_integration         # same doctest CLI as unit binary
```

Plus the legacy integration binaries (being migrated to the doctest integration binary one-by-one):

```bash
bash test/run_unit_tests.sh               # runs fmi_test, smem2_test, sa2ref_test, bwt_seed_strategy_test, xeonbsw
```

### Run regression checks

Most regression scripts expect the caller to have staged their inputs, named by environment variables — see the comment block at the top of each script, and `test/regression/README.md` for the contract. The source-only lints take neither a binary nor fixtures, so they are the cheapest thing to run:

```bash
# No build, no fixtures: these read src/ and ci.yml directly.
bash test/regression/ndebug_gate_lint.sh
bash test/regression/debug_macro_flag_lint.sh
```

For a script that does need the binary, the phiX-backed ones use a committed fixture, so they need no download and no third-party tool:

```bash
make                                             # builds ./bwa-mem3
BWA_MEM3="$(pwd)/bwa-mem3" \
COMPAT_PHIX_FA="$(pwd)/test/fixtures/phix.fa" \
COMPAT_WORK_DIR=/tmp/compat-bytes \
bash test/regression/compat_byte_identical.sh
```

The chr22 scripts are the expensive end: they want a chr22 reference indexed for both `bwa` and `bwa-mem3` plus a holodeck read simulation, which is why CI caches them. `ci.yml` is the reference for how each script's inputs get staged.

## Running tests in CI

- **ci.yml** runs unit tests on every matrix row (`build-and-test` and, with the same steps, `build-variant-rows`), integration tests on the four widened canonical rows, and regression tests on the canonical AVX2 configuration — split between the canonical matrix row (the scripts that need its built tree, such as the Makefile checks) and the `canonical-regressions` job, which builds the same binary alongside the matrix and runs the ones that need only the binary and fixtures — except `chr22_parity.sh`, which runs on every row; the checks that need a differently-configured build of that row (debug macros, `TESTING_BUILD`, ASAN), which run in the `rebuild-variants` job alongside the matrix; and the source-only lints, which run in their own jobs alongside the build matrix (they need no binary, so they do not wait on it).
- **CI depth.** Every change lands through the merge queue, and its `merge_group` run checks the exact commit that lands at full depth. A `pull_request` run, repeated on every push to the branch, is light unless the PR's diff touches a kernel, harness or build path: the SIMD kernels and the headers they include (the `ext/sse2neon` submodule too), the allocator of the banded-SW DP slab (`src/bwa_sparse_buf.*`), the rescue harnesses and the kernels' unit tests, `Makefile`, `test/Makefile`, the clang-19 install action, `ci.yml` or the script itself. The list and the diff live in `.github/scripts/ci-depth.sh`, which exports `CI_DEPTH=full|light` to the steps and falls back to `full` whenever it cannot compute the diff. A light run on a PR based on `main` or `devel-aln` still runs every job and every check except three deep safety nets for the kernels: the rescue kernel sweeps (`rescue_prune_eq`, `rescue_band_harness`) run at about a fifth of their jobs on every row instead of full counts on the canonical, ARM64 and gcc rows; the canonical row reports `SKIP` for the AVX-512BW kswv unit tests; and the MSan padded-lane gate does not run (it reports as skipped, which counts as passing). A light PR that goes green can therefore still fail one of those in the queue, though only through a change outside the paths that guard them.
- **Release PRs.** A `pull_request` run on the release-please branch builds and tests nothing: its jobs are skipped, and one small job reports the build rows' names so that every required check passes. The merge queue tests the release commit in full.
- **Stacked PRs.** While a PR's base is neither `main` nor `devel-aln`, its runs keep the lints, the canonical AVX2 row with its regressions, and ARM64, and skip Coverage (so Codecov reports nothing), Rebuild variants, the MSan gate, the no-mimalloc, single-binary and gcc-compat rows, the profiling build, `docs.yml` and `proto-neon-kswv.yml`. Retargeting the PR to `main` does not start a run, whether you do it or GitHub does when the parent's branch is deleted. Push to the branch (a rebase onto `main` does) or close and reopen the PR to get the full set; re-running the old run keeps the old base. Until then the three rows stay pending as required checks and the PR cannot enter the merge queue.
- JUnit artifacts are uploaded per row (artifacts `unit-results-<row>` and `integration-results-<row>`; the unit artifact holds one `unit-results-<job-index>-shard<k>.xml` per unit-test shard). Download them from a failed run's Actions page to see fine-grained assertion output.
- **proto-neon-kswv.yml** runs `./test/bwa_mem3_tests_unit --test-suite="unit/kswv"` and compares ARM and x86 alignments on proto branches, and on pull requests to `main` that touch `src/`, the build or the workflow's own tests. It does not run in the merge queue.

## Adding a unit test

Unit tests are doctest `TEST_CASE`s in `test/unit/test_*.cpp`. They must:

1. Use only synthetic inputs: read no committed fixture (a test that does is an integration test). A case may write scratch files it generates itself, inside a `bwa_tests::TempDir` (`temp_dir.h`), so long as they are removed when it ends: a corrupt index header, captured stderr, or a real index of a few kilobases of synthetic contigs built and loaded with `bwa_tests::TempIndex` (`temp_index.h`). An index a fixture shares across cases is loaded once and its files deleted at once with `drop_files()`, so the case that builds it leaves none behind.
2. Complete in <100 ms each.
3. Be tagged with `doctest::test_suite("unit/<module>")` (or wrapped in a `TEST_SUITE("unit/<module>") { ... }` block), where `<module>` names the code under test. Reuse an existing module where one fits; add a new one when none does. The modules in use in `test/unit/` are: `aln_input`, `alnreg_sort_dedup`, `alt_lift`, `bam_aux_append_propagation`, `bam_pa_tag_parity`, `bandedswa`, `bandedswa-asym`, `bandedswa-gap-bound`, `bandedswa-signed8`, `bandedswa-zdrop`, `bandedswa_cpg`, `bgzf_decode_threads`, `blockbwt`, `bns_contig_len`, `bns_get_seq`, `bns_pos2rid`, `bns_restore`, `bns_seq_strip_space`, `bsw`, `bwa_sparse_buf`, `bwa_thp`, `bwamem`, `chain`, `chain_cap`, `chain_flat_key`, `chain_flt`, `chain_weight_clamp`, `cigar`, `cohort_coord`, `cohort_engine`, `cohort_sink`, `dedup_word_sort`, `dist_fingerprint`, `ext-tier-partition`, `extend_csub`, `extension`, `fastq_list`, `fatal_exit`, `flt_chained_seeds`, `fmi`, `fmi_count_bounds`, `fmi_pread_from_stream`, `fmi_seed_api_layout`, `gen_cigar`, `huge_pages`, `index_load_threads`, `ksort_permutation`, `kstring_long`, `ksw_global2`, `kswv`, `kswv_cpg`, `kt_for`, `libsais_build`, `madvise`, `mapq_primary`, `matesw_capacity`, `mem_io`, `mem_seed`, `mem_stream`, `meth-asym-directed`, `meth_alt_live`, `meth_model`, `meth_nm_md`, `meth_opts`, `meth_project_mapq`, `meth_scoring`, `min_ext_len`, `mpi_mem_util`, `neon_movemask`, `neon_soa_pack`, `nt4_decode`, `offset_writer`, `pac_slurp_and_close`, `pair`, `pair64_sort`, `pestat`, `preread_hold`, `proc_freq`, `pwrite_request_size`, `read_arena`, `read_memo`, `read_pack`, `rescue_band`, `rescue_rb_index`, `run_in_child`, `sam_encode`, `sam_hdr_emit`, `seq_reverse`, `seqbuf_capacity_guard`, `shm_hugepage_warn`, `shm_range_pmd`, `simd_dispatch`, `smaps_vma_parser`, `smem`, `smem_dedup`, `test_framework`, `tie_break`, `ungapped_fastpath`, `util`, `utils`, `xa_regen` (regenerate from the repo root with `grep -rhoE '(test_suite|TEST_SUITE)\("unit/[^"]+"' test/unit/*.cpp | sed -E 's/.*unit\///; s/"$//' | LC_ALL=C sort -u`). Some older files in `test/unit/` carry no suite tag; doctest runs them in its default suite, so `--test-suite` filters skip them and they are selected by name (`-tc`) instead. Tag new tests. doctest's `test_suite` decorator is overriding (not additive) — chaining `* doctest::test_suite("a") * doctest::test_suite("b")` keeps only the last one — so encode the category and module as a single slash-separated string.
4. Stand alone. CI runs the binary as concurrent shards (`test/run_unit_shards.sh`), each a separate process running a contiguous slice of the cases, so a case cannot rely on an earlier case having run in the same process, and any scratch file must get a unique name (`mkstemp(3)`, or the pid in the name) rather than a fixed path.

Template:

```cpp
// test/unit/test_<module>.cpp
#include "doctest/doctest.h"
#include "<framework-header>.h"

TEST_CASE("short description of behavior"
          * doctest::test_suite("unit/<module>")) {
    // Arrange
    auto input = /* construct synthetic input */;
    // Act
    auto result = function_under_test(input);
    // Assert
    CHECK(result == expected);
}
```

Use `SUBCASE` for parameterized variants:

```cpp
TEST_CASE("behavior across inputs" * doctest::test_suite("unit/<module>")) {
    SUBCASE("small input")   { /* ... */ }
    SUBCASE("empty input")   { /* ... */ }
    SUBCASE("huge input")    { /* ... */ }
}
```

To filter by category or module, use a glob: `--test-suite="unit/*"` selects everything under `unit/`, `--test-suite="*/kswv"` selects every category's `kswv` tests.

Framework helpers available in `test/framework/`:
- `bwa_tests::build_scoring_matrix`, `default_scoring_matrix` (scoring.h)
- `bwa_tests::gen_{random,exact_match,all_mismatch,homopolymer,sub_cluster,with_n_bases}_pair` (seqpair_gen.h)
- `bwa_tests::BatchBuffers` (seqpair_batch.h)
- `bwa_tests::run_scalar_ksw` (ksw_runner.h)
- `bwa_tests::run_kswv_batch` (kswv_runner.h)
- `bwa_tests::kswr_{score,coords,score2}_eq` (kswr_cmp.h)
- `bwa_tests::TempDir` (temp_dir.h)
- `bwa_tests::StderrCapture`, `QuietStderr` (stderr_capture.h)
- `bwa_tests::BandTrace` (cigar_band_trace.h)
- `bwa_tests::TempIndex`, `Contig`, `nt4`, `revcomp` (temp_index.h)

The file is picked up automatically by the wildcard rule in `test/Makefile` — no Makefile edits needed when adding a new `test_*.cpp`.

## Adding an integration test

Same as unit tests, but:
- Lives in `test/integration/test_*.cpp` (note the `test_` prefix — plain `.cpp` files in that dir are reserved for the legacy binaries in flight).
- Tagged with `doctest::test_suite("integration/<module>")` (same overriding-decorator caveat as unit).
- May load fixtures from `test/fixtures/`. Fixtures must be committed, ≤100 KB, and come with a documented regeneration procedure.
- Runtime budget per `TEST_CASE`: <10 s.

## Adding a regression test

Write a standalone bash script in `test/regression/<name>.sh`:
- `set -euo pipefail` at the top.
- Document required env-var inputs in the comment block.
- Emit `PASS:` / `FAIL:` lines; exit nonzero on failure.
- Add a row to `test/regression/README.md`.
- Wire it into `.github/workflows/ci.yml`: a script that needs only the built `bwa-mem3` and fixtures goes in the `canonical-regressions` job; one that needs the canonical row's built tree goes in `build-and-test` with the `if: matrix.canonical == true` gate.

A script that runs the binary under each SIMD tier with a batched kswv kernel that the host has sources `test/framework/simd_tiers.sh`, whose `simd_sweep_tiers` lists them (avx2 and, where the runner has it, avx512bw on x86; neon on arm64), as `all_tiers_parity.sh`, `band_cert_identity.sh`, `dash_read_as_n.sh` and `meth_context_identity.sh` do; a script that needs only the tier the binary dispatches to calls its `simd_detect_tier` (`rescue_prune_identity.sh`). `all_tiers_parity.sh` and `band_cert_identity.sh` run only in `canonical-regressions`, so on x86 alone; the `mem` CLI scripts (`mem_cli_basics.sh` and the `mem_*_cli.sh` scripts built on the same helpers) also run on the Linux ARM64 row, gated on `matrix.os == 'ubuntu-24.04-arm'` in `build-and-test`, to cover neon.

Scripts that check `bwa-mem3 mem` output field by field can source the shared helpers in `test/framework/mem_cli.sh` (see `test/regression/mem_cli_basics.sh` for a complete example): `mem_cli_setup_synth` copies and indexes the committed synthetic reference `test/fixtures/mem_synth.fa` (the header of its generator, `test/tools/mem_synth_ref.c`, lists the contigs and planted repeats, so expected coordinates can be worked out by hand), `mem_cli_mem` runs `mem` under one tier (`BWAMEM3_FORCE_TIER`) for each of `mem_cli_tiers` (`mem_cli_mem_status` for a run expected to fail, and `mem_cli_expect_fail` to check its exit and error message in one go; `mem_cli_ref_name` names a reference a script indexes itself), `mem_cli_primary`, `mem_cli_col`, `mem_cli_tag` and `mem_cli_tags` read records back, `mem_cli_count` counts the records an awk condition selects, and `mem_cli_verdict` decides the verdict the script prints (a run with no check, a failed check, or a `mem_cli_seq` slice that failed inside a command substitution is a failure). `test/regression/mem_cli_selftest.sh` checks the helpers themselves. The helpers are written for bash 3.2 and POSIX awk so the scripts also run on a macOS checkout, but CI runs them only on Linux (`canonical-regressions` and the ARM64 row), so that portability is not checked there.

A script that checks a run's read numbering (equal-score ties are broken by a hash of the global read index) can source `test/framework/tie_fixture.sh`, whose `tie_fixture_generate <dir>` writes a fixed paired-end fixture full of such ties: a reference with one 1 kb block copied 18 times and 8000 pairs, half of them inside a copy (`item_hooks.sh` and `dist_subset_identity.sh` use it).

Choose regression over integration when:
- The test shells out to bwa-mem3 (or any other binary) as a process.
- The test diffs against a third-party tool's output (bwa, bwa-meth, samtools).
- The test needs fixtures >100 KB or downloaded at CI time.

## Debugging a failing test

```bash
./test/bwa_mem3_tests_unit --test-case="*kswv*" --success  # verbose
./test/bwa_mem3_tests_unit --test-case="*kswv*" --break    # break into debugger on failure
./test/bwa_mem3_tests_unit --test-case="*foo*" --subcase="bar"  # run single SUBCASE

# Re-run kswv tests with the original phase-0/phase-1 diagnostics:
BWA_TESTS_DEBUG_PHASE0=1 BWA_TESTS_DEBUG_PHASE1=1 \
  ./test/bwa_mem3_tests_unit --test-suite="unit/kswv"
```

For a test using `std::mt19937(seed)`, reproduce locally by editing the seed and running the full binary — there is no persistent "last-failing-seed" record.

## Upgrading doctest

1. Pick a new upstream tag from <https://github.com/doctest/doctest/releases>.
2. Fetch the header:
   ```bash
   curl -sSL -o ext/doctest/doctest.h \
     https://raw.githubusercontent.com/doctest/doctest/<new-tag>/doctest/doctest.h
   ```
3. Compute and record the new SHA256 in `ext/doctest/VERSION`:
   ```bash
   shasum -a 256 ext/doctest/doctest.h
   ```
4. Run the full test suite locally on x86 and ARM.
5. Push to a branch and verify CI passes on every matrix row before merging.
6. Commit with message `build(ext): upgrade doctest to <new-tag>`.

## Framework reference

| Header                           | What                                           |
|----------------------------------|------------------------------------------------|
| `framework/scoring.h`            | `ScoringMatrix` type, `build_scoring_matrix`   |
| `framework/seqpair.h`            | `TestPair` struct                              |
| `framework/seqpair_gen.h`        | Deterministic TestPair generators              |
| `framework/seqpair_batch.h`      | `BatchBuffers` — flat-layout packer            |
| `framework/ksw_runner.h`         | Scalar `run_scalar_ksw`, default gap/xtra      |
| `framework/kswv_runner.h`        | Two-pass `run_kswv_batch`                      |
| `framework/kswr_cmp.h`           | Score / coord / score2 comparators             |
| `framework/ext_result.h`         | `ExtResult`: one extension's six result fields |
| `framework/junit_reporter.h`     | CI matrix-row banner                           |
| `framework/test_main.cpp`        | Shared `main()` (single doctest IMPL TU)       |
| `framework/temp_dir.h`           | `TempDir`: scratch directory, removed on destruction or earlier with `remove()`; `anon_temp_fd`: an already-unlinked scratch file |
| `framework/temp_path.h`          | C99 scratch files and directories under `$TMPDIR` (`bwa_test_mkstemp`, `bwa_test_mkdtemp`, `bwa_test_temp_template`), for the standalone C tests and any test that wants a plain path in a buffer; `temp_dir.h` builds on it |
| `framework/stderr_capture.h`     | `StderrCapture`, `QuietStderr`: scoped stderr redirection |
| `framework/cigar_band_trace.h`   | `BandTrace`: the band `bwa_gen_cigar3` / `bwa_gen_cigar4` ran the global DP at, from their `-v 4` trace, or -1 when no DP ran |
| `framework/temp_index.h`         | `TempIndex`: a real index of test contigs, built and loaded in a `TempDir` (`drop_files()` deletes the files and keeps the loaded index); `nt4`, `revcomp` |
| `framework/mem_record_fixture.h` | Hand-built inputs for the record writers (`mem_aln2sam`, `mem_aln_to_bam`): a two-contig reference, a read and alignments, with no index |
| `framework/simd_tiers.sh`        | `simd_sweep_tiers`: the SIMD tiers a regression script sweeps; `simd_detect_tier`, `simd_tier_rank`: the tier a binary dispatches to, and tier order |
| `framework/dna.sh`               | `dna_revcomp`: the reverse complement regression scripts build reads with |
| `framework/mem_cli.sh`           | Source-only shell helpers for the `mem` CLI regression scripts |
| `framework/pipeline_env.sh`      | `clear_pipeline_env`: unsets the `BWA_MEM3_*` pipeline settings (BGZF workers, read-ahead, streaming, batch and cohort-slice shape) whose defaults `input_error_reporting.sh` and `thread_determinism.sh` check |
