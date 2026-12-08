# Regression test framework

bwa-mem3 has three categories of tests — **unit**, **integration**, and **regression** — plus a separate **benchmark harness** in `bench/`. Understanding the distinction helps you choose where to add a new test and what to expect from CI.

## Test categories

| Category | Binary / runner | Fixtures | CI scope |
|---|---|---|---|
| unit | `test/bwa_mem3_tests_unit` | None; all inputs synthetic | Every matrix row |
| integration | `test/bwa_mem3_tests_integration` | Small committed FASTAs / FMI in `test/fixtures/` | SSE4.1, AVX2, ARM64 Linux, macOS ARM |
| regression | `test/regression/*.sh` | Committed phiX in `test/fixtures/`; chr22 downloaded by CI, with reads simulated by holodeck; bwa for the parity diffs | Mostly the canonical AVX2 configuration (the canonical row, and the `canonical-regressions` job that builds the same binary alongside it); a few run on every row, and the source-only lints run in jobs of their own. `test/regression/README.md` has the per-script breakdown |

**Unit tests** must use only synthetic inputs generated programmatically and complete in under 100 ms each. They exercise individual kernels in isolation: kswv scoring, banded Smith-Waterman, KSW, FM-index operations, SMEM extraction, BAM encoding, and pair handling.

**Integration tests** may load small committed fixtures from `test/fixtures/` and have a per-test budget of 10 seconds. They exercise cross-component paths: index loading, SMEM-to-alignment pipelines, and output format validation.

**Regression tests** are standalone bash scripts that shell out to the `bwa-mem3` binary, may diff against third-party tool output (bwa, bwa-meth, samtools), and require fixtures that are either committed to the fixtures directory or downloaded by CI at run time. The source-only lints are the exception: each one reads files already in the repository — `src/`, `ci.yml`, the `Makefile`, the regression scripts, or the README beside them, depending on the lint — so they need no binary and no fixtures, and run in their own CI jobs.

## Running tests locally

```bash
# Build the aligner and test binaries
make
make -C test -j$(nproc 2>/dev/null || sysctl -n hw.ncpu)

# Run all unit tests
./test/bwa_mem3_tests_unit

# Run all integration tests
./test/bwa_mem3_tests_integration

# Run a specific test case or suite
./test/bwa_mem3_tests_unit --test-case="*kswv*"
./test/bwa_mem3_tests_unit --test-suite="unit/kswv"
./test/bwa_mem3_tests_unit --test-suite-exclude=slow

# Verbose output (also print passing assertions)
./test/bwa_mem3_tests_unit --success
```

The `make test` target is a convenience shortcut that builds and runs the unit and integration binaries, the standalone regression tests (see [Standalone regression tests](#standalone-regression-tests)) and a set of regression scripts:

```bash
make test
```

### Running a regression test locally

Most regression scripts take their inputs from environment variables naming a binary and its fixtures — see the comment block at the top of each script, and `test/regression/README.md` for the contract. The lints need no binary and no fixtures, so they are the cheapest thing to run. Most take no environment either, only an optional directory naming what to check: the delimited source-only-lint block in `test/regression/README.md` names exactly those, with the argument each one takes. `shell_lint.sh` is the near-miss worth knowing about — it takes the same optional directory, but also honours `SHELL_LINT_REQUIRED`, so it is deliberately *not* in that block. Two examples:

```bash
bash test/regression/ndebug_gate_lint.sh        # no build, no fixtures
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

## Test framework

The unit and integration binaries are built on [doctest](https://github.com/doctest/doctest), a single-header C++ test framework. Tests are discovered by file glob: any `test/unit/test_*.cpp` file is compiled into the unit binary; any `test/integration/test_*.cpp` file is compiled into the integration binary. No Makefile edit is needed when adding a new `test_*.cpp`.

### Test organisation

Tag each `TEST_CASE` with `doctest::test_suite("category/module")`:

```cpp
TEST_CASE("nrow==0 batch does not store out of bounds"
          * doctest::test_suite("unit/kswv")) {
    // ...
}
```

The `test_suite` decorator is overriding (not additive). Encode the category and module as a single slash-separated string: `unit/<module>` for unit tests and `integration/<module>` for integration tests, where the module is one of those listed in `test/TESTING.md` (e.g. `kswv`, `bandedswa`, `pair`). The one exception is the temporary `test/integration/placeholder.cpp`, which exists only so the integration binary links while the legacy integration binaries are migrated, and is tagged with the bare `integration` suite.

### Framework helpers

The `test/framework/` directory provides helpers shared across test files:

| Header | Provides |
|---|---|
| `scoring.h` | `ScoringMatrix`, `build_scoring_matrix`, `default_scoring_matrix` |
| `seqpair.h` | `TestPair` struct |
| `seqpair_gen.h` | Deterministic pair generators: random, exact-match, all-mismatch, homopolymer, sub-cluster, N-bases |
| `seqpair_batch.h` | `BatchBuffers` — flat-layout packer for kswv batch input |
| `ksw_runner.h` | `run_scalar_ksw`, default gap/extra parameters |
| `kswv_runner.h` | Two-pass `run_kswv_batch` |
| `kswr_cmp.h` | Score / coordinate / score2 comparators |
| `junit_reporter.h` | CI matrix-row banner and JUnit XML output |

### Debugging a failing test

```bash
# Break into debugger at the first failing assertion
./test/bwa_mem3_tests_unit --test-case="*kswv*" --break

# Run a single SUBCASE
./test/bwa_mem3_tests_unit --test-case="*foo*" --subcase="bar"

# Enable per-phase diagnostics for kswv tests
BWA_TESTS_DEBUG_PHASE0=1 BWA_TESTS_DEBUG_PHASE1=1 \
  ./test/bwa_mem3_tests_unit --test-suite="unit/kswv"
```

JUnit artifacts are uploaded per CI matrix row (artifacts `unit-results-<row>` and `integration-results-<row>`; the unit artifact holds one `unit-results-<job-index>-shard<k>.xml` per unit-test shard) and available on the Actions run page.

> **Tip — Use ASAN for memory bugs**
>
> Build with `make ASAN=1 test` to catch out-of-bounds writes in vectorised kernels.
> The kswv_nrow_zero_test specifically exercises the nrow==0 path that triggered a
> pre-allocation store bug; ASAN reports this immediately rather than at a later
> allocator operation.

## Standalone regression tests

Some regression tests live outside the doctest harness, as standalone binaries. Most are built and run by `make test`; a few are script-driven. Among them:

- `kswv_nrow_zero_test` — binary; exercises the all-len1==0 batch path in every SIMD kswv variant. Catches the nrow==0 rowMax store overrun from issue #38 / upstream bwa-mem2 PR #289.
- `shm_section_find_test` — binary; exercises the shared-memory index section-find logic.
- `mimalloc_free_before_init_test` — binary; calls `free(NULL)` from the executable's `.preinit_array`, before mimalloc is initialised, and fails if the static mimalloc override crashes there (issue #781). Linux with `USE_MIMALLOC=1` only; other builds print SKIP.
- `shm_pack_round_trip_test` — script-driven, invoked via `test/shm_pack_round_trip_test.sh`, which builds the phiX index first.

Additional integration shell scripts in `test/`:

| Script | What it tests |
|---|---|
| `pg_cl_escape_test.sh` | `@PG CL:` tab/newline escape in SAM headers |
| `mimalloc_loaded_test.sh` | mimalloc override is active when `USE_MIMALLOC=1` |
| `shm_round_trip_test.sh` | `bwa-mem3 shm` load / list / drop cycle; with the index staged, the first-slice read-ahead is held until the attach by default (`BWA_MEM3_PREREAD_HOLD=0\|1` overrides), each such run exiting 0 with the disk run's records |
| `shm_meth_test.sh` | `--meth` index compatibility with `shm` |
| `help_prescan_test.sh` | `--help` prints without running alignment |
| `proc_freq_calibration_test.sh` | startup does not sleep to calibrate `proc_freq`; `mem` reports a tick rate inside a generous MHz band, and at `-v 4` that it came from CNTFRQ_EL0 (aarch64) or the run window rather than a sleep; `index` prints a finite "Total time taken" no longer than the wall time measured around it (the branches of `proc_freq_resolve()` are unit-tested in `test/unit/test_proc_freq.cpp`) |
| `bam_compress_warn_test.sh` | the `--bam=N` single-writer-thread warning fires once, for the resolved level only |
| `libsais_*.sh` | libsais index correctness vs. BWA / determinism |

The weekly `rolling-glibc` workflow builds bwa-mem3 in an `archlinux:latest` container, which tracks new glibc releases far sooner than the CI runners, and runs `mimalloc_loaded_test.sh`, the helper self-test `test/regression/mem_cli_selftest.sh` and `test/regression/mem_cli_basics.sh` there. A failure opens an issue titled "rolling-glibc canary failed", or comments on it if it is already open.

## Benchmark harness (`bench/`)

`bench/` is a separate performance measurement harness used during development to gate performance PRs. It is not part of the CI test suite.

```bash
cp bench/config.env.example bench/config.env
# Edit config.env to point at your index, reads, and binary paths
bench/run.sh baseline         # N trials; appends to bench/results.csv
bench/run.sh candidate        # N trials on the candidate binary
bench/compare.sh baseline candidate  # wall-clock / RSS / md5 delta report
```

Each run records: tag, host, architecture, binary path, thread count, trial index, wall-clock seconds, max RSS (KB), and a golden md5 (single-threaded, `@PG`-stripped SAM). The md5 verifies byte-identical output across builds; wall-clock is the primary performance metric.

---

**See also:**
[Building from source](building.md) ·
[SIMD dispatch architecture](simd-dispatch.md) ·
[Contributing](contributing.md) ·
[What's Different → Correctness fixes](../whats-different/correctness.md) ·
[What's Different → Build & infrastructure](../whats-different/build-infra.md)
