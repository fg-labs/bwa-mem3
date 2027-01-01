# Changelog

## [0.20.0](https://github.com/fg-labs/bwa-mem3/compare/v0.19.0...v0.20.0) (2027-01-01)


### ⚠ BREAKING CHANGES

* **index:** `mem` and `shm` refuse an existing index with a repeated contig name, or with a contig longer than 2,147,483,647 bases, which upstream stores with a negative length. Correct the FASTA and run `index` again.
* **shm:** an index staged by v0.19.0 or earlier is not attached (`mem` loads it from disk) and `bwa-mem3 shm -d` no longer removes it. Run the old release's `bwa-mem3 shm -d` before upgrading (it also drops every index upstream bwa has staged), then stage the index again with this release.
* **mem:** `mem` with paired files of different read counts exits 1 instead of warning and exiting 0, also under `--compat`. bwa and bwa-mem2 warn and exit 0.
* **fast:** --fast output changes (mate rescue no longer uses the --rescue-kmer=6 band), except under --meth-context cpg, which keeps the band and its old output. Outside cpg, --fast --rescue-skip is now an error; use --fast --rescue-kmer --rescue-skip for the old behaviour. --fast --rescue-band=N likewise needs an explicit --rescue-kmer to band.

### Features

* add `pestat` and `mem --insert-size-file` to pin the insert-size distribution ([#970](https://github.com/fg-labs/bwa-mem3/issues/970)) ([3437bd0](https://github.com/fg-labs/bwa-mem3/commit/3437bd051482e9b39aaac4dd5b474d9985f841a0)), closes [#888](https://github.com/fg-labs/bwa-mem3/issues/888)
* **build:** build with the committed PGO profile by default ([#1024](https://github.com/fg-labs/bwa-mem3/issues/1024)) ([9745192](https://github.com/fg-labs/bwa-mem3/commit/9745192c9eef1c06d727f594259c5c2ecdf6a024)), closes [#963](https://github.com/fg-labs/bwa-mem3/issues/963)
* **index:** convert an existing bwa index with convert-index ([#1049](https://github.com/fg-labs/bwa-mem3/issues/1049)) ([22cc0a3](https://github.com/fg-labs/bwa-mem3/commit/22cc0a3c5dae50414fe8225618c89210135b0585)), closes [#1047](https://github.com/fg-labs/bwa-mem3/issues/1047)
* **mem:** align a --fastq-list of FASTQs with a read group per row ([#1048](https://github.com/fg-labs/bwa-mem3/issues/1048)) ([80c99c2](https://github.com/fg-labs/bwa-mem3/commit/80c99c295b8a635dec76590b21de57a6f5f781dd))


### Bug Fixes

* **alt:** flag the last `.alt` name when the file has no final newline ([#1009](https://github.com/fg-labs/bwa-mem3/issues/1009)) ([23d4c12](https://github.com/fg-labs/bwa-mem3/commit/23d4c12a17c10af19d6ba19f4c0d8b77d26e54fb))
* **bam:** stop wrapping `-C` integer tags of 2^31 and above to int32 ([#1018](https://github.com/fg-labs/bwa-mem3/issues/1018)) ([988a2a0](https://github.com/fg-labs/bwa-mem3/commit/988a2a081ed08fc01cfb1500e8ceec45d5b8226f))
* **bandedSWA:** charge the full 128 for a `-B 128` mismatch on NEON ([#986](https://github.com/fg-labs/bwa-mem3/issues/986)) ([b8cd1dc](https://github.com/fg-labs/bwa-mem3/commit/b8cd1dcf23b85b5b9a4c8e5590998d47f297d799))
* **build:** compile the test objects with libbwa.a's arch flags ([#1077](https://github.com/fg-labs/bwa-mem3/issues/1077)) ([2e68307](https://github.com/fg-labs/bwa-mem3/commit/2e683070b8e222360b9ecefb0ace8db04360cf85))
* **build:** ignore an enclosing repository in `scripts/version.sh` ([#997](https://github.com/fg-labs/bwa-mem3/issues/997)) ([1e2fb9c](https://github.com/fg-labs/bwa-mem3/commit/1e2fb9c5c8e7b4de0c2595fb473d6e3ef20f4ebb))
* **build:** leave installed htslib and mimalloc alone ([#1069](https://github.com/fg-labs/bwa-mem3/issues/1069)) ([79402d8](https://github.com/fg-labs/bwa-mem3/commit/79402d83e3630d1b4ab238aa9681ccfbe8fc6c71))
* **build:** quote the macOS dev rpath so checkout paths with spaces link ([#907](https://github.com/fg-labs/bwa-mem3/issues/907)) ([afb4f6e](https://github.com/fg-labs/bwa-mem3/commit/afb4f6eaf4a91a92b2b39e047adbe2dffa5e82af)), closes [#899](https://github.com/fg-labs/bwa-mem3/issues/899)
* **build:** rebuild `libhts.a` and `libz-ng.a` after a submodule bump ([#999](https://github.com/fg-labs/bwa-mem3/issues/999)) ([c22bce2](https://github.com/fg-labs/bwa-mem3/commit/c22bce2355e7d6def7fbf599250ae8febd0c1950))
* **build:** rebuild the test objects when the parent's flags change ([#1072](https://github.com/fg-labs/bwa-mem3/issues/1072)) ([9975330](https://github.com/fg-labs/bwa-mem3/commit/9975330261cfdeb1019d987fdc073b16292d3699))
* **bwamem:** gate extension tiers on the gap costs each kernel holds ([#989](https://github.com/fg-labs/bwa-mem3/issues/989)) ([65515fe](https://github.com/fg-labs/bwa-mem3/commit/65515fecb52b5d9a1ff2b94be5fecb7545d0f8e5))
* **index:** drop whitespace inside FASTA sequence lines ([#1005](https://github.com/fg-labs/bwa-mem3/issues/1005)) ([417c4cd](https://github.com/fg-labs/bwa-mem3/commit/417c4cd57939222edb51ee9f3f7fc98706bbb347))
* **index:** keep the old index when a forced rebuild fails ([#979](https://github.com/fg-labs/bwa-mem3/issues/979)) ([c657e43](https://github.com/fg-labs/bwa-mem3/commit/c657e43adfaa5c0621c9d90d072aff6714828360))
* **index:** name a `> chr1` FASTA record by its first word ([#1036](https://github.com/fg-labs/bwa-mem3/issues/1036)) ([49b2234](https://github.com/fg-labs/bwa-mem3/commit/49b2234f6a97bff90450b31a241ca4ffda801e79))
* **index:** name convert-index in every command that reads an index ([#1062](https://github.com/fg-labs/bwa-mem3/issues/1062)) ([0536e5c](https://github.com/fg-labs/bwa-mem3/commit/0536e5cfdbd3eae452745ac036cdb58cfa4e87b6))
* **index:** refuse a contig longer than `INT32_MAX` bases ([#1001](https://github.com/fg-labs/bwa-mem3/issues/1001)) ([ab2b75a](https://github.com/fg-labs/bwa-mem3/commit/ab2b75af6ddc2cbd52300898fc969a8bc827ac5a))
* **index:** refuse repeated or empty contigs and an inconsistent `.ann` ([#1000](https://github.com/fg-labs/bwa-mem3/issues/1000)) ([44f4347](https://github.com/fg-labs/bwa-mem3/commit/44f4347620158f893a61e2d39bd8ec693d5b83a3))
* **index:** write a stray `>`, `@` or `+` as `N` in the `--meth` seed ([#1035](https://github.com/fg-labs/bwa-mem3/issues/1035)) ([102239d](https://github.com/fg-labs/bwa-mem3/commit/102239dd138e0067e490b3040b80662cbaade09f))
* **mem:** drop non-header lines of the `.hdr`/`.dict` sidecar ([#1011](https://github.com/fg-labs/bwa-mem3/issues/1011)) ([7fa55a3](https://github.com/fg-labs/bwa-mem3/commit/7fa55a3530ec508973108761ebf6036c1fa8c341))
* **mem:** exit 1, not 134, on errors raised while the workers align ([#991](https://github.com/fg-labs/bwa-mem3/issues/991)) ([4dd0932](https://github.com/fg-labs/bwa-mem3/commit/4dd09321f463f1f8e23da973027a241e0871d62b))
* **mem:** fail when paired files have different read counts ([#983](https://github.com/fg-labs/bwa-mem3/issues/983)) ([62b1c1b](https://github.com/fg-labs/bwa-mem3/commit/62b1c1ba83001d9ceac7d04ece6ff13554cf6f7c))
* **mem:** fail when the `-H` file cannot be opened ([#1015](https://github.com/fg-labs/bwa-mem3/issues/1015)) ([2b01e76](https://github.com/fg-labs/bwa-mem3/commit/2b01e766ff7c41f58f3a16a5f78b7965217298ef))
* **mem:** ignore the `@HD` of a `.dict` header sidecar ([#1043](https://github.com/fg-labs/bwa-mem3/issues/1043)) ([f77eff9](https://github.com/fg-labs/bwa-mem3/commit/f77eff923f614f84dba2fe62f072a65802868698))
* **mem:** make -p tie-breaks on mixed input independent of the batch size ([#1058](https://github.com/fg-labs/bwa-mem3/issues/1058)) ([6198592](https://github.com/fg-labs/bwa-mem3/commit/6198592427777a95204ea2e13cb80e2a9209eb89)), closes [#972](https://github.com/fg-labs/bwa-mem3/issues/972)
* **mem:** refuse a non-default `-z` under `--compat=bwa-mem2` ([#1007](https://github.com/fg-labs/bwa-mem3/issues/1007)) ([ec350cc](https://github.com/fg-labs/bwa-mem3/commit/ec350cc3e9b1ab859f891b760cf8276b8d963149))
* **mem:** refuse an -o path that is the reference FASTA or a read file ([#930](https://github.com/fg-labs/bwa-mem3/issues/930)) ([bb8e92b](https://github.com/fg-labs/bwa-mem3/commit/bb8e92bc6c7f6cd8be6fc254d6fe42646f229531)), closes [#875](https://github.com/fg-labs/bwa-mem3/issues/875)
* **mem:** refuse an empty `ID:` in the `-R` read group line ([#1003](https://github.com/fg-labs/bwa-mem3/issues/1003)) ([5c812e3](https://github.com/fg-labs/bwa-mem3/commit/5c812e35d21a608a105f47eb05c85cfa6324c243))
* **mem:** strictly parse and bound the remaining numeric mem options ([#984](https://github.com/fg-labs/bwa-mem3/issues/984)) ([75314bc](https://github.com/fg-labs/bwa-mem3/commit/75314bcd05cef49db407fabad6965d36b7be9a80))
* **mem:** treat `-o -` as stdout for SAM text output ([#1010](https://github.com/fg-labs/bwa-mem3/issues/1010)) ([2ce4f4e](https://github.com/fg-labs/bwa-mem3/commit/2ce4f4e4f24bb0c404fdd32c8a5a504e89803c9f))
* **mem:** write `*` as the SEQ of an empty read in SAM text ([#1008](https://github.com/fg-labs/bwa-mem3/issues/1008)) ([8c02149](https://github.com/fg-labs/bwa-mem3/commit/8c021492d0f5954bd7ebfa75b1cf2620c26d2125))
* **meth:** apply the `--chimera-qc` cap to the mate's `MQ:i` and `SA:Z` ([#993](https://github.com/fg-labs/bwa-mem3/issues/993)) ([595981d](https://github.com/fg-labs/bwa-mem3/commit/595981de35c4fa3b818bf9a24ef2d35600ffcff7))
* **meth:** realign without the seed prune a template left with a live ALT hit ([#1023](https://github.com/fg-labs/bwa-mem3/issues/1023)) ([489c083](https://github.com/fg-labs/bwa-mem3/commit/489c083011b4f7fee8e24ac91412cde496c7cdb6))
* **meth:** write `XL` and `OA` after `pa`, as SAM text and `--bam` do ([#1055](https://github.com/fg-labs/bwa-mem3/issues/1055)) ([0ece1d3](https://github.com/fg-labs/bwa-mem3/commit/0ece1d3b24e8f0cf4705fdfbd13411408c241073))
* **meth:** write IUPAC read letters as N in forward-strand SEQ ([#994](https://github.com/fg-labs/bwa-mem3/issues/994)) ([13872ae](https://github.com/fg-labs/bwa-mem3/commit/13872ae077c69ec54e35be5cef4dc525f7e58da1))
* **output:** leave out a `-C` comment tag the aligner also writes ([#1004](https://github.com/fg-labs/bwa-mem3/issues/1004)) ([878eccd](https://github.com/fg-labs/bwa-mem3/commit/878eccd3fd4b52a48a82a64c6b174a031ea5f86d))
* **reader:** cut a -p batch between templates so no pair is split ([#971](https://github.com/fg-labs/bwa-mem3/issues/971)) ([675a4f9](https://github.com/fg-labs/bwa-mem3/commit/675a4f9740949bcf26040492a40c7c623071a0c3))
* **reader:** keep a read whole past a NUL byte under `--legacy-reader` ([#1019](https://github.com/fg-labs/bwa-mem3/issues/1019)) ([4894910](https://github.com/fg-labs/bwa-mem3/commit/489491022d4e9f746938403c8c9478f4a9b9d459))
* **reader:** refuse SAM, BAM and CRAM read input ([#1059](https://github.com/fg-labs/bwa-mem3/issues/1059)) ([ba7eff1](https://github.com/fg-labs/bwa-mem3/commit/ba7eff1f1f40203f7df989cca05a43fc13503fc2))
* **reader:** reject a FASTQ record cut before its + line ([#975](https://github.com/fg-labs/bwa-mem3/issues/975)) ([403e6d9](https://github.com/fg-labs/bwa-mem3/commit/403e6d97c35e06e907b6c2c5bd6f70e5f85ac59f))
* **reader:** stop at a lone record header at end of input, as kseq does ([#973](https://github.com/fg-labs/bwa-mem3/issues/973)) ([2a3c5ac](https://github.com/fg-labs/bwa-mem3/commit/2a3c5ac9a126b10563d87c0f0e913dc3930fbd0d))
* **shm:** do not attach a staged index to another index of its basename ([#967](https://github.com/fg-labs/bwa-mem3/issues/967)) ([f194949](https://github.com/fg-labs/bwa-mem3/commit/f194949d7d6b5266dd8d63b0a4c55d4345d48e35))
* **shm:** refuse `shm -u` for another SA rate on a staged index ([#1017](https://github.com/fg-labs/bwa-mem3/issues/1017)) ([7d95c6c](https://github.com/fg-labs/bwa-mem3/commit/7d95c6ca16b114fd7638d1ec4b5192896c582fbd))
* **shm:** stop sharing upstream bwa's shared-memory names ([#1006](https://github.com/fg-labs/bwa-mem3/issues/1006)) ([8786505](https://github.com/fg-labs/bwa-mem3/commit/87865051d11de1da642d3face9ff0b24e8479ad1))
* **shm:** warn of a 1 GB stage without its table only once it is made ([#990](https://github.com/fg-labs/bwa-mem3/issues/990)) ([b492aa3](https://github.com/fg-labs/bwa-mem3/commit/b492aa378148845115fcbd5658dcf9656750d3a9))


### Performance

* **chain:** rank weight-sorted chains by index in the `--fast` cap ([#1051](https://github.com/fg-labs/bwa-mem3/issues/1051)) ([82f01ab](https://github.com/fg-labs/bwa-mem3/commit/82f01ab96f26a2603a67b9809ca47a3a21cb8e19))
* **cigar:** certify the ungapped diagonal past the band bound, with an int16-lane excursion scan ([#1037](https://github.com/fg-labs/bwa-mem3/issues/1037)) ([c1be1e5](https://github.com/fg-labs/bwa-mem3/commit/c1be1e5841b1d01500a9dff62f75f929c655a6f8))
* **fast:** drop --rescue-kmer=6 from --fast so rescue keeps exact pruning ([#1032](https://github.com/fg-labs/bwa-mem3/issues/1032)) ([1adf03b](https://github.com/fg-labs/bwa-mem3/commit/1adf03b41c24668ef2e7e49e487bde726d93b4ba))
* **fmi:** one popcount per count in the --low-memory 128-row layout ([#966](https://github.com/fg-labs/bwa-mem3/issues/966)) ([b275373](https://github.com/fg-labs/bwa-mem3/commit/b275373b398844d51b5802ee19914849fcf96266)), closes [#879](https://github.com/fg-labs/bwa-mem3/issues/879)
* **index:** sort the suffixes of a large reference in batches ([#1034](https://github.com/fg-labs/bwa-mem3/issues/1034)) ([ab47d58](https://github.com/fg-labs/bwa-mem3/commit/ab47d589a53df08136fc277a830b305c1754f8d8))
* **rescue:** cut mate-rescue work without changing output ([#1075](https://github.com/fg-labs/bwa-mem3/issues/1075)) ([0178248](https://github.com/fg-labs/bwa-mem3/commit/0178248f9fa1a23a18ca76f7e9b29622f530d2a4))


### Refactoring

* **alt:** parse .alt CIGARs without htslib in the alignment core ([#978](https://github.com/fg-labs/bwa-mem3/issues/978)) ([17a2e54](https://github.com/fg-labs/bwa-mem3/commit/17a2e54030cc43eef068fa3e606eb1cfe6f1abba)), closes [#812](https://github.com/fg-labs/bwa-mem3/issues/812)
* **bam:** share one tag block between `--bam` and `--meth` ([#998](https://github.com/fg-labs/bwa-mem3/issues/998)) ([f0da0a3](https://github.com/fg-labs/bwa-mem3/commit/f0da0a3e91b016a3ecede4487410f66d7bb0d4e8))
* delete code behind macros no build defines, and `MATE_SORT` ([#1002](https://github.com/fg-labs/bwa-mem3/issues/1002)) ([0472ad5](https://github.com/fg-labs/bwa-mem3/commit/0472ad5f3e0f4e48a0403f80629a725697a19745))
* delete dead functions, wrappers and the `.0123` shm stream ([#1016](https://github.com/fg-labs/bwa-mem3/issues/1016)) ([088b0c5](https://github.com/fg-labs/bwa-mem3/commit/088b0c57a0bf2c4f499c6ce55b2bdb1c696cb710))
* fold the always-on V17 macro and drop unused tprof indices ([#1031](https://github.com/fg-labs/bwa-mem3/issues/1031)) ([73367c0](https://github.com/fg-labs/bwa-mem3/commit/73367c09d0e5ae262f7ada175b71b969d413182b))
* **mem:** add the --fastq-list manifest parser ([#1044](https://github.com/fg-labs/bwa-mem3/issues/1044)) ([090d1b1](https://github.com/fg-labs/bwa-mem3/commit/090d1b19d95711468b700ab9dd1c3b1012e68d2d))
* **mem:** carry the read-group ID on the options, not a global ([#1039](https://github.com/fg-labs/bwa-mem3/issues/1039)) ([e2108aa](https://github.com/fg-labs/bwa-mem3/commit/e2108aa930855a9a25fd367b07b292bf482a1ca5))
* **mem:** drop the 79 dead `out_opened` guards in `main_mem` ([#1061](https://github.com/fg-labs/bwa-mem3/issues/1061)) ([ca20ddf](https://github.com/fg-labs/bwa-mem3/commit/ca20ddf27ded074485d6778df5a07bc868386586))
* **mem:** read input through per-row streams ([#1041](https://github.com/fg-labs/bwa-mem3/issues/1041)) ([ffc57e4](https://github.com/fg-labs/bwa-mem3/commit/ffc57e4542cbb731c0a8a71329813c6658a692f3))


### Documentation

* add a top-level page on running in low memory ([#1068](https://github.com/fg-labs/bwa-mem3/issues/1068)) ([1c64765](https://github.com/fg-labs/bwa-mem3/commit/1c64765d7c1b5bb8aad8a024ab868a9123b2d30d)), closes [#1026](https://github.com/fg-labs/bwa-mem3/issues/1026)
* **mem:** -I describes per-batch insert-size inference ([#951](https://github.com/fg-labs/bwa-mem3/issues/951)) ([96f9bd6](https://github.com/fg-labs/bwa-mem3/commit/96f9bd664b32ec845f13818e4602bb9a263b0066))
* **mem:** document that `--compat` mate rescue differs from upstream at `-O x,0` ([#987](https://github.com/fg-labs/bwa-mem3/issues/987)) ([fff3fd5](https://github.com/fg-labs/bwa-mem3/commit/fff3fd5c45adad319def7503a096442ca950a1c5))
* **meth:** say that `--set-as-failed` clears the proper-pair flag ([#996](https://github.com/fg-labs/bwa-mem3/issues/996)) ([dd892b5](https://github.com/fg-labs/bwa-mem3/commit/dd892b58dc6476df8cb1c209cb1fd16c131c842d))
* **output:** show the CRAM recipe, mem --bam piped to samtools view -C ([#1021](https://github.com/fg-labs/bwa-mem3/issues/1021)) ([8432446](https://github.com/fg-labs/bwa-mem3/commit/84324464e92b8f67c07ed7cd6d064fd637244a86))
* **readme:** update performance tables for v0.19.0 ([#937](https://github.com/fg-labs/bwa-mem3/issues/937)) ([f1e0773](https://github.com/fg-labs/bwa-mem3/commit/f1e0773e7a0dbad5a5f0ce0c2f3e8e0d84efb049))

## [0.19.0](https://github.com/fg-labs/bwa-mem3/compare/v0.18.0...v0.19.0) (2026-12-14)


### Features

* **index:** add an opt-in 32-byte occurrence checkpoint layout (--compact-occ) ([#830](https://github.com/fg-labs/bwa-mem3/issues/830)) ([45b5615](https://github.com/fg-labs/bwa-mem3/commit/45b5615d9d6a7416c2bb456718bb71c980230ef8))
* **mem:** --low-memory, a text-sampled suffix array on the compact layout ([#846](https://github.com/fg-labs/bwa-mem3/issues/846)) ([02d0a32](https://github.com/fg-labs/bwa-mem3/commit/02d0a32479378212b4d2cd3994b4f0af67857f5e))
* **mem:** --max-rescue-window skips mate rescue over windows longer than N ([#892](https://github.com/fg-labs/bwa-mem3/issues/892)) ([d16f71b](https://github.com/fg-labs/bwa-mem3/commit/d16f71b9088df2246e8e69ab411a539ce4913498))
* **mem:** conversion-blind --meth MAPQ (--meth-mapq) ([#817](https://github.com/fg-labs/bwa-mem3/issues/817)) ([c55fb39](https://github.com/fg-labs/bwa-mem3/commit/c55fb3984b00d3346f0e570553d7813adcdbaf63))
* **meth:** add meth_opts_check, the --meth cross-option checks without exit ([#806](https://github.com/fg-labs/bwa-mem3/issues/806)) ([39d1c28](https://github.com/fg-labs/bwa-mem3/commit/39d1c28de37b8e96e0f7baa7e1756db4bbbc1a09)), closes [#805](https://github.com/fg-labs/bwa-mem3/issues/805)
* **meth:** support ALT projection with consistent MAPQ ([#860](https://github.com/fg-labs/bwa-mem3/issues/860)) ([1b1a434](https://github.com/fg-labs/bwa-mem3/commit/1b1a434a84e9e1be2ce7a2739132af390e0a2e77))
* **seed:** size the seed jump table depth by the reference, 12 on hg38 ([#844](https://github.com/fg-labs/bwa-mem3/issues/844)) ([3613181](https://github.com/fg-labs/bwa-mem3/commit/36131819a32dc4c226e601570dfd866038ec9ac1))
* **shm:** stage compact-occ and low-memory indexes on 1 GB huge pages ([#849](https://github.com/fg-labs/bwa-mem3/issues/849)) ([2426dc7](https://github.com/fg-labs/bwa-mem3/commit/2426dc7e52fbeedc80c119851074e2e6d6bb8700))
* **shm:** stage the compact checkpoint layout, and warn when a staged index is not on huge pages ([#831](https://github.com/fg-labs/bwa-mem3/issues/831)) ([5c0f281](https://github.com/fg-labs/bwa-mem3/commit/5c0f2817f09e092d91eeab17c55678b2ae9dd612))
* **shm:** stage the index on 1 GB huge pages with shm --huge-pages ([#814](https://github.com/fg-labs/bwa-mem3/issues/814)) ([c9ab06e](https://github.com/fg-labs/bwa-mem3/commit/c9ab06ee2c2ee628f9b5cea805d439085ae19ffe))
* **simd:** build the avx512bw kernels with AVX-512VL and DQ ([#828](https://github.com/fg-labs/bwa-mem3/issues/828)) ([e14cca8](https://github.com/fg-labs/bwa-mem3/commit/e14cca89c293fd0d106cf579488998a74212c856))


### Bug Fixes

* give the per-read seeding arrays their own capacity ([#837](https://github.com/fg-labs/bwa-mem3/issues/837)) ([#880](https://github.com/fg-labs/bwa-mem3/issues/880)) ([18ced46](https://github.com/fg-labs/bwa-mem3/commit/18ced460a998a1e075f7da1f805a5d6b509ea9da))
* **index:** check the memory budget before writing any index file ([#818](https://github.com/fg-labs/bwa-mem3/issues/818)) ([917fff7](https://github.com/fg-labs/bwa-mem3/commit/917fff73e4c107e282198ac2834a37cfe1f4ed2d))
* **index:** validate index structure and require explicit overwrites ([#832](https://github.com/fg-labs/bwa-mem3/issues/832)) ([d8f6ff2](https://github.com/fg-labs/bwa-mem3/commit/d8f6ff22d380bfa506ed3432d71158c6e2976a3f))
* **ksw:** score stripe-crossing insertions exactly at an insertion gap open of 0 ([#886](https://github.com/fg-labs/bwa-mem3/issues/886)) ([b6decc5](https://github.com/fg-labs/bwa-mem3/commit/b6decc5fdfbebe4b415053e0bca93cca9dad916a)), closes [#867](https://github.com/fg-labs/bwa-mem3/issues/867) [#883](https://github.com/fg-labs/bwa-mem3/issues/883)
* **mem:** reprice a --rescue-kmer mate on its K-mer band only ([#825](https://github.com/fg-labs/bwa-mem3/issues/825)) ([f4654b5](https://github.com/fg-labs/bwa-mem3/commit/f4654b5b3f260d93697b5970993c07e3292d1bd2))
* **mem:** reprice every rescued mate in the --meth MAPQ cap ([#824](https://github.com/fg-labs/bwa-mem3/issues/824)) ([ba42a1a](https://github.com/fg-labs/bwa-mem3/commit/ba42a1a1dfe9085e3b384cb726b0ba93cab0cf68))
* **meth:** cap conversion-blind MAPQ at the shadow's emitted MAPQ ([#869](https://github.com/fg-labs/bwa-mem3/issues/869)) ([c74cdb0](https://github.com/fg-labs/bwa-mem3/commit/c74cdb0f1697c18bdfdf0259ade9b181b7e78128))
* **mimalloc:** bump to v3.4.5 to fix startup segfault on glibc 2.44 ([#881](https://github.com/fg-labs/bwa-mem3/issues/881)) ([0d47b48](https://github.com/fg-labs/bwa-mem3/commit/0d47b482f0e720bf078dcc7aa7f1f248533edbfe))
* report an out-of-memory ALT/AH sidecar check, and stop grep -q pipes reading a match as a miss ([#873](https://github.com/fg-labs/bwa-mem3/issues/873)) ([a0481cb](https://github.com/fg-labs/bwa-mem3/commit/a0481cb2458cfd434fc7ba6e8459e12e8211ccd2))
* **rescue:** check selected-width gap costs on short rescue windows ([#897](https://github.com/fg-labs/bwa-mem3/issues/897)) ([9384df9](https://github.com/fg-labs/bwa-mem3/commit/9384df91a49b8cc6c32dc1e88d5996588bf49f6d))
* **rescue:** keep 16-bit rescue jobs that can saturate on ksw_align2 ([#891](https://github.com/fg-labs/bwa-mem3/issues/891)) ([b80905c](https://github.com/fg-labs/bwa-mem3/commit/b80905cce92f1faffcd367ea34ec83b98f9c1e82))
* **rescue:** keep lazy score2 off at an insertion gap open of 0 ([#868](https://github.com/fg-labs/bwa-mem3/issues/868)) ([887e6bc](https://github.com/fg-labs/bwa-mem3/commit/887e6bc9a75351b1367a5c6cb7f837f402f4986a))
* **rescue:** score rescue windows longer than 32767 rows with ksw_align2 ([#884](https://github.com/fg-labs/bwa-mem3/issues/884)) ([c3cc278](https://github.com/fg-labs/bwa-mem3/commit/c3cc278754962b8343389228004bf0e61a3440d4)), closes [#810](https://github.com/fg-labs/bwa-mem3/issues/810)
* seed_run_non_acgt overflow bound, layout fixture write checks, paired cp_occ_size_bytes ([#853](https://github.com/fg-labs/bwa-mem3/issues/853)) ([c172dc4](https://github.com/fg-labs/bwa-mem3/commit/c172dc4a0687dfb717c43a74fb65983868b490de))
* **shm:** keep the registry lock single-holder across shm -d ([#819](https://github.com/fg-labs/bwa-mem3/issues/819)) ([07f7251](https://github.com/fg-labs/bwa-mem3/commit/07f72515c46d52985a1e4d90c21926c5e5ce0a87))
* **shm:** roll back staging after SA sample read failures ([#834](https://github.com/fg-labs/bwa-mem3/issues/834)) ([4c5961c](https://github.com/fg-labs/bwa-mem3/commit/4c5961c550e45400615f1a38b096891876fca7ed))


### Performance

* **bandedSWA:** stop 8-bit extension lanes once final, and leaner 8-bit kernels on AVX2, AVX-512BW and Apple silicon ([#854](https://github.com/fg-labs/bwa-mem3/issues/854)) ([3874241](https://github.com/fg-labs/bwa-mem3/commit/387424116b616514aa6a0f8ead77f8e733310e12))
* **bandedSWA:** stop 8-bit lanes every caller clips, and faster 16-bit extension kernels ([#862](https://github.com/fg-labs/bwa-mem3/issues/862)) ([0bd4345](https://github.com/fg-labs/bwa-mem3/commit/0bd434531f930a9806eaecc9085a1bcf42a9062c))
* **bwtseed:** find a walk's first minSeedLen bases right to left, per CPU ([#839](https://github.com/fg-labs/bwa-mem3/issues/839)) ([2fa889a](https://github.com/fg-labs/bwa-mem3/commit/2fa889a41f5c57795002ad5fe8db21130a9f35f3))
* **extend:** hold back non-first chain seeds on long reads ([#852](https://github.com/fg-labs/bwa-mem3/issues/852)) ([b86745c](https://github.com/fg-labs/bwa-mem3/commit/b86745cd6933640fafdd810a9200a9636fa4f2fa))
* **extend:** skip extending the seeds the containment purge discards ([#850](https://github.com/fg-labs/bwa-mem3/issues/850)) ([522b218](https://github.com/fg-labs/bwa-mem3/commit/522b2189959541190e00bc9c2dd6ed717bbe6f24))
* **extend:** vector ungapped scan, wider ungapped HIT certificate, leaner Pass 3 ([#851](https://github.com/fg-labs/bwa-mem3/issues/851)) ([27e3204](https://github.com/fg-labs/bwa-mem3/commit/27e320482feb8968a67b7eaac3846963208c07b1))
* **index:** pack SA-sample high parts to 1 bit on GRCh38-sized references ([#829](https://github.com/fg-labs/bwa-mem3/issues/829)) ([5d1416f](https://github.com/fg-labs/bwa-mem3/commit/5d1416f4419bc281aae411b9dc07795c483734c4))
* **index:** use 4 index-load workers on Zen 3 and report timings at -v 4 ([#833](https://github.com/fg-labs/bwa-mem3/issues/833)) ([511e924](https://github.com/fg-labs/bwa-mem3/commit/511e924a84f5102970231293d0ea28c6f7f6b526))
* **mem:** pool work items, dedup and pack the extension sorts, and narrow probe-rung lanes ([#857](https://github.com/fg-labs/bwa-mem3/issues/857)) ([d97eb45](https://github.com/fg-labs/bwa-mem3/commit/d97eb45d223a51d10f02df152c5b30a66dd6bce8))
* **meth:** compare unique seed matches with the seed text read through the original pac ([#842](https://github.com/fg-labs/bwa-mem3/issues/842)) ([bf5d41d](https://github.com/fg-labs/bwa-mem3/commit/bf5d41d754689b93d4ae60b53c355e323c310c91))
* **meth:** faster --meth seeding, mate rescue, 16-bit extension, read memo and SAM output ([#866](https://github.com/fg-labs/bwa-mem3/issues/866)) ([c282466](https://github.com/fg-labs/bwa-mem3/commit/c282466fbcd091fbe8908fb9cbbf86612795709a))
* **output:** faster SAM, XA and BAM writing, and unsynced SAM-like BAM/--meth output ([#865](https://github.com/fg-labs/bwa-mem3/issues/865)) ([c8a4398](https://github.com/fg-labs/bwa-mem3/commit/c8a43988bdd2a39079746751d17fcde4459d4363))
* **reader:** read ahead during the index load, hold reads two bits a base, and inflate BGZF on worker threads ([#864](https://github.com/fg-labs/bwa-mem3/issues/864)) ([a5fd070](https://github.com/fg-labs/bwa-mem3/commit/a5fd070813a2a3b5f95beec6fad9a837bf5808a1))
* **rescue:** batch long rescue windows at an insertion gap open of 0 ([#898](https://github.com/fg-labs/bwa-mem3/issues/898)) ([4f31cc4](https://github.com/fg-labs/bwa-mem3/commit/4f31cc467cf6d7e8df20ce6442134cf7d60b40b6))
* **rescue:** faster mate-rescue kernels on x86 and NEON (banding on x86, 64-lane band groups, AVX2 small calls at AVX-512BW) ([#863](https://github.com/fg-labs/bwa-mem3/issues/863)) ([ea3e579](https://github.com/fg-labs/bwa-mem3/commit/ea3e5793789e41afe0b627c90e9d3405827aac62))
* **rescue:** merge rescued regions into the mate list once and compute rescue score2 only where SAM emit reads it ([#855](https://github.com/fg-labs/bwa-mem3/issues/855)) ([d1c099d](https://github.com/fg-labs/bwa-mem3/commit/d1c099d1ac21ca932c311ae51101abb765c35bc8))
* **rescue:** run lazy rescue score2 at an insertion gap open of 0 ([#887](https://github.com/fg-labs/bwa-mem3/issues/887)) ([d21af05](https://github.com/fg-labs/bwa-mem3/commit/d21af0577ea4ecfe9fe0de26b787ad4dbb130f50)), closes [#867](https://github.com/fg-labs/bwa-mem3/issues/867)
* **rescue:** run rescue windows of up to 65535 rows through the batched kernels ([#885](https://github.com/fg-labs/bwa-mem3/issues/885)) ([006c8b9](https://github.com/fg-labs/bwa-mem3/commit/006c8b92f3d7ab20496fc9f8bc31bfb936b04ad5))
* **sa:** retire SA walks early and reuse SMEM coordinates ([#841](https://github.com/fg-labs/bwa-mem3/issues/841)) ([e8a637f](https://github.com/fg-labs/bwa-mem3/commit/e8a637fa96a2003dda410af1c4053d45e3e3bb99))
* **sa:** walk a unique match's l row and use unique-match SA tags under --compat=bwa-mem2 ([#847](https://github.com/fg-labs/bwa-mem3/issues/847)) ([cb8c3e2](https://github.com/fg-labs/bwa-mem3/commit/cb8c3e2d9a6584f55d4f321b361d80c34f0526dc))
* **seed:** pack the seed jump table and its lookups, hint refills, skip the SMEM copy-back ([#843](https://github.com/fg-labs/bwa-mem3/issues/843)) ([71b06d5](https://github.com/fg-labs/bwa-mem3/commit/71b06d5051a7fe542763670ed01aaef62b4fa5f5))
* **seed:** shrink the SMEM record to 32 bytes and tighten the x86 occurrence steps ([#845](https://github.com/fg-labs/bwa-mem3/issues/845)) ([de47b8a](https://github.com/fg-labs/bwa-mem3/commit/de47b8ac7977eb432deae11fdd9f6131536c1d7f))
* **shm:** stage the seed jump table in the shm segment ([#848](https://github.com/fg-labs/bwa-mem3/issues/848)) ([1526ecc](https://github.com/fg-labs/bwa-mem3/commit/1526ecc3a6564854bacaf4f086831b492511f668))
* **smem:** end SMEM walks and backward steps sooner ([#835](https://github.com/fg-labs/bwa-mem3/issues/835)) ([832dcd8](https://github.com/fg-labs/bwa-mem3/commit/832dcd8aff89f51d972d6dafa3e0e2e3c310ba7f))


### Documentation

* **mem:** note that a &lt;cmd read input runs a command ([#872](https://github.com/fg-labs/bwa-mem3/issues/872)) ([5932d95](https://github.com/fg-labs/bwa-mem3/commit/5932d95de3e5fcb6f95c15b4ba9e0d46e7dbe51a)), closes [#693](https://github.com/fg-labs/bwa-mem3/issues/693)
* **meth:** clarify ALT-aware mapping and projection limits ([#858](https://github.com/fg-labs/bwa-mem3/issues/858)) ([436ef05](https://github.com/fg-labs/bwa-mem3/commit/436ef05ed469ab34225f0497578ebfb26e54e11a))
* **readme:** update performance tables for v0.18.0 ([#804](https://github.com/fg-labs/bwa-mem3/issues/804)) ([6a68ee1](https://github.com/fg-labs/bwa-mem3/commit/6a68ee16da2b26be6ab3b7ce8d507baa62784e68))
* state bwa-mem2 index compatibility and the --meth memory floor ([#813](https://github.com/fg-labs/bwa-mem3/issues/813)) ([1814595](https://github.com/fg-labs/bwa-mem3/commit/18145958ad75202057a002c40cb145bd9c322964))

## [0.18.0](https://github.com/fg-labs/bwa-mem3/compare/v0.17.0...v0.18.0) (2026-11-16)


### Features

* **index:** support prefixed minimal methylation indexes ([#794](https://github.com/fg-labs/bwa-mem3/issues/794)) ([3f4035c](https://github.com/fg-labs/bwa-mem3/commit/3f4035cfd41cb14886700d0fc8abfd68091bfeab))
* **mem:** add --alt-project to let ALT haplotypes decide placement ([#775](https://github.com/fg-labs/bwa-mem3/issues/775)) ([2a1e91b](https://github.com/fg-labs/bwa-mem3/commit/2a1e91bae89c2e94d8264304c871184cc27eeac8))
* **mem:** add --tie-break name for input-order-independent tie-breaks ([#767](https://github.com/fg-labs/bwa-mem3/issues/767)) ([d7c34ee](https://github.com/fg-labs/bwa-mem3/commit/d7c34ee926134e8365a9400294169edc7418708e))


### Bug Fixes

* drop a sidecar @RG/@PG whose ID the user header redeclares ([#796](https://github.com/fg-labs/bwa-mem3/issues/796)) ([84ce223](https://github.com/fg-labs/bwa-mem3/commit/84ce2237e3a0ed384cd6bd31f8e1f4af88279760))
* **mem:** honor -I in the first sliced batch's mate-concordant chain cap ([#768](https://github.com/fg-labs/bwa-mem3/issues/768)) ([ec195b2](https://github.com/fg-labs/bwa-mem3/commit/ec195b2027f51bff0480c87a75535df93cb418cb))
* **mem:** report a .alt read failure under --alt-project, not the BED option ([#802](https://github.com/fg-labs/bwa-mem3/issues/802)) ([0368a60](https://github.com/fg-labs/bwa-mem3/commit/0368a60001874372f8203aade5cf1c8934324068))
* **pair:** compute mem_pair's tie key without signed shift overflow ([#771](https://github.com/fg-labs/bwa-mem3/issues/771)) ([9fe2f94](https://github.com/fg-labs/bwa-mem3/commit/9fe2f940a11fa5fa27037542848ef24676d4862c))


### Documentation

* **mem,regression:** complete the fork-flag lists and the regression script table ([#772](https://github.com/fg-labs/bwa-mem3/issues/772)) ([3f0f6c4](https://github.com/fg-labs/bwa-mem3/commit/3f0f6c4aec4e0288a4caed3956a205325f4e66d1))
* **meth:** clarify directional library requirements ([#793](https://github.com/fg-labs/bwa-mem3/issues/793)) ([16ea0e8](https://github.com/fg-labs/bwa-mem3/commit/16ea0e86d8fec51e0d0cbd23c8b548bfe0a46889))
* **readme:** update performance tables for v0.17.0 ([#766](https://github.com/fg-labs/bwa-mem3/issues/766)) ([b078208](https://github.com/fg-labs/bwa-mem3/commit/b078208506faeec7673235bc19461df4cf8066dd))

## [0.17.0](https://github.com/fg-labs/bwa-mem3/compare/v0.16.0...v0.17.0) (2026-11-07)


### ⚠ BREAKING CHANGES

* **meth:** bare --meth output changes (scores, MAPQ, NM, some placements and clipping). Pass --meth-scoring collapsed to keep the previous behaviour.
* **mem:** under -u, the alternative-hit list is now written as XB:Z instead of XA:Z (SAM text, --bam and --meth). Output without -u is unchanged. A pipeline that ran -u and read XA:Z must read XB:Z instead.

### Features

* **mem:** add `--md full|short|none` to choose the MD tag ([#754](https://github.com/fg-labs/bwa-mem3/issues/754)) ([01f5f39](https://github.com/fg-labs/bwa-mem3/commit/01f5f39afa888a5ec9ebcc2350dde5164db93425))
* **meth:** default EM-seq/bisulfite --meth-scoring to genomic ([#756](https://github.com/fg-labs/bwa-mem3/issues/756)) ([bb56c84](https://github.com/fg-labs/bwa-mem3/commit/bb56c8439c4deb7df7e34461e34fdaf2f963d76b))


### Bug Fixes

* bound finite pair scores before integer conversion ([#743](https://github.com/fg-labs/bwa-mem3/issues/743)) ([9f09cec](https://github.com/fg-labs/bwa-mem3/commit/9f09cecb1f8a1851608d69c244ac7070b3c918bf))
* **build:** keep LTO when lld needs ld.bfd's library search directories ([#713](https://github.com/fg-labs/bwa-mem3/issues/713)) ([14272d8](https://github.com/fg-labs/bwa-mem3/commit/14272d8cdfd4097a1e55ff4063aec32f3746c478))
* **build:** match LLVM archive tools to clang-19 ([#738](https://github.com/fg-labs/bwa-mem3/issues/738)) ([a32a987](https://github.com/fg-labs/bwa-mem3/commit/a32a987f1363dcc84e8a1ce2876ed2b70e3f251d))
* **build:** probe the AVX2 floor from a plain x86-64 baseline ([#753](https://github.com/fg-labs/bwa-mem3/issues/753)) ([279fdc6](https://github.com/fg-labs/bwa-mem3/commit/279fdc62bf165fe6bb4dffc59ca5f66b77ac93b2))
* **build:** validate LTO archives with native and LTO consumers ([#736](https://github.com/fg-labs/bwa-mem3/issues/736)) ([ef0216a](https://github.com/fg-labs/bwa-mem3/commit/ef0216af477d40913e93e84d31b4744d357b0044))
* defer inconclusive input metadata errors to open ([#744](https://github.com/fg-labs/bwa-mem3/issues/744)) ([6c43e96](https://github.com/fg-labs/bwa-mem3/commit/6c43e96ea011780f1154f17c2913643648b92595))
* **io:** give SAM text and --bam one header, and map --bam contigs by name ([#692](https://github.com/fg-labs/bwa-mem3/issues/692)) ([175984e](https://github.com/fg-labs/bwa-mem3/commit/175984ec2ad8cb9b1b65ab278fe0d706d50cb5c1))
* **mem:** name the -u hit list XB:Z, as bwa does ([#690](https://github.com/fg-labs/bwa-mem3/issues/690)) ([19a0574](https://github.com/fg-labs/bwa-mem3/commit/19a0574f7c26e97c7736fd8b10dce89596b3b081))
* **meth:** warn when em-seq is combined with --meth-scoring neutral ([#734](https://github.com/fg-labs/bwa-mem3/issues/734)) ([cc888bb](https://github.com/fg-labs/bwa-mem3/commit/cc888bb1714e03828a8f3f59704b9d76885a96cd))
* **shm:** hold the stager lock only for the registry update ([#760](https://github.com/fg-labs/bwa-mem3/issues/760)) ([99ac733](https://github.com/fg-labs/bwa-mem3/commit/99ac73366fcb1ced4930c0e58582b2c15710e119))
* **shm:** reject unregistered shared-memory segments ([#745](https://github.com/fg-labs/bwa-mem3/issues/745)) ([057b9d0](https://github.com/fg-labs/bwa-mem3/commit/057b9d0e1268f563397870e7e20df8f2f6a78c8e))
* track test archives and match reader compile flags ([#746](https://github.com/fg-labs/bwa-mem3/issues/746)) ([07b5d7d](https://github.com/fg-labs/bwa-mem3/commit/07b5d7df068fc807616206850ec7161ea47260fd))


### Performance

* **bam:** sync the single-threaded BGZF writer every 32 MiB, not only at close ([#727](https://github.com/fg-labs/bwa-mem3/issues/727)) ([3ac3df8](https://github.com/fg-labs/bwa-mem3/commit/3ac3df87b33e778a58c94e852b88e6b49b2e8c3b))
* **bsw:** capture the 16-bit query end in-cell and fold it once per row ([#708](https://github.com/fg-labs/bwa-mem3/issues/708)) ([62123fc](https://github.com/fg-labs/bwa-mem3/commit/62123fc7e62b8d6412958e4b6b0fa6c35b731e5c))
* **bsw:** compact finished lanes in 16-bit NEON and x86 extension kernels ([#720](https://github.com/fg-labs/bwa-mem3/issues/720)) ([a96a22b](https://github.com/fg-labs/bwa-mem3/commit/a96a22b45e554735d5657e62a5be7297e1b5cd41))
* **bsw:** lean per-row bookkeeping in the AVX-512BW 8-bit kernel ([#710](https://github.com/fg-labs/bwa-mem3/issues/710)) ([731e31a](https://github.com/fg-labs/bwa-mem3/commit/731e31ac1693d5973d72444b2b126dfc51891e05))
* **bsw:** run the 128-bit 16-bit band trim as a counted loop ([#711](https://github.com/fg-labs/bwa-mem3/issues/711)) ([005dc99](https://github.com/fg-labs/bwa-mem3/commit/005dc996c4887452a943d3c456ee3ae3450fbd85))
* **bwamem:** pick the 16-bit pair order per call from the len1 &lt; len2 majority ([#715](https://github.com/fg-labs/bwa-mem3/issues/715)) ([6a641a5](https://github.com/fg-labs/bwa-mem3/commit/6a641a5e9a023a2efb8576b59b14518aeb54e1ff))
* **chain:** filter each read's chains at the end of chaining, while they are cached ([#719](https://github.com/fg-labs/bwa-mem3/issues/719)) ([c5b8653](https://github.com/fg-labs/bwa-mem3/commit/c5b8653470762281d79a8ce17b9d04cf909e8bf0))
* **cigar:** vectorize five-symbol CIGAR annotation walks on NEON ([#739](https://github.com/fg-labs/bwa-mem3/issues/739)) ([67dca71](https://github.com/fg-labs/bwa-mem3/commit/67dca71612bcdf57fec05504795a389a4c41832a))
* **ext:** probe non-HIT extensions up to 512 bases in the certified rung ([#698](https://github.com/fg-labs/bwa-mem3/issues/698)) ([ffcc9a9](https://github.com/fg-labs/bwa-mem3/commit/ffcc9a9c93c50d2bae7271cf7457679b1a30dbd1))
* **ext:** scan the ungapped analyzer's tail in one 16-byte step on AVX2 ([#696](https://github.com/fg-labs/bwa-mem3/issues/696)) ([3773dec](https://github.com/fg-labs/bwa-mem3/commit/3773decee07e61778a0a2e90eac717df03b0d201))
* **ext:** use probe-rung buckets 8 apart and fill their lane groups ([#695](https://github.com/fg-labs/bwa-mem3/issues/695)) ([bec55f4](https://github.com/fg-labs/bwa-mem3/commit/bec55f496059dc2d11426e037eacb9fdba1b91dd))
* **kstring:** format unsigned longs two digits at a time ([#741](https://github.com/fg-labs/bwa-mem3/issues/741)) ([18a4df5](https://github.com/fg-labs/bwa-mem3/commit/18a4df56ced146943095348f636308c063b3b73d))
* **kswv:** all-pad columns and backward query-end rescan in the AVX-512BW u8 kernel ([#717](https://github.com/fg-labs/bwa-mem3/issues/717)) ([43082bb](https://github.com/fg-labs/bwa-mem3/commit/43082bbd1231176610da9c70095fd1ed24c5d346))
* **mem:** cut per-read memory under --meth with byte-identical output ([#763](https://github.com/fg-labs/bwa-mem3/issues/763)) ([597687c](https://github.com/fg-labs/bwa-mem3/commit/597687ca7128c8e752d4d5a7bfcb1787d1b006fc))
* **mem:** put the occurrence table on 1 GB pages under --huge-pages ([#716](https://github.com/fg-labs/bwa-mem3/issues/716)) ([2cc0550](https://github.com/fg-labs/bwa-mem3/commit/2cc0550bc04cc60fb5e37f13465fd00115279b86))
* **rescue:** return FULL from the prune filter once the hit gate is provably exceeded ([#718](https://github.com/fg-labs/bwa-mem3/issues/718)) ([d7b745b](https://github.com/fg-labs/bwa-mem3/commit/d7b745b906b0829e2b18c5023b2cf53b216a2d09))
* **thp:** skip the smaps walk when no THP warning is possible ([#709](https://github.com/fg-labs/bwa-mem3/issues/709)) ([a283e56](https://github.com/fg-labs/bwa-mem3/commit/a283e56d01a199930be9f609f0194351fae80f6b))
* **xa:** generate XA slots only for single-end alignments that will be emitted ([#740](https://github.com/fg-labs/bwa-mem3/issues/740)) ([6211043](https://github.com/fg-labs/bwa-mem3/commit/6211043b469a5cb2f090fb9ad4788f7de95d79cb))


### Documentation

* HN:i is on supplementary records too, and counts shadowed hits ([#691](https://github.com/fg-labs/bwa-mem3/issues/691)) ([e3d7ad1](https://github.com/fg-labs/bwa-mem3/commit/e3d7ad1d3fae2cb7a92d6e611fb8c72e84b31030))
* **mem,shm,ungapped_ext:** correct proof and validation-scope statements ([#759](https://github.com/fg-labs/bwa-mem3/issues/759)) ([3b6abc6](https://github.com/fg-labs/bwa-mem3/commit/3b6abc6ef0eaac97a81dffac1a80ceb12531b363))
* **readme:** update performance tables for v0.16.0 ([#729](https://github.com/fg-labs/bwa-mem3/issues/729)) ([7185269](https://github.com/fg-labs/bwa-mem3/commit/7185269b51d9709c1099abba6fba102a90f5dba0))
* **test:** list the ext-tier-partition unit module in TESTING.md ([#702](https://github.com/fg-labs/bwa-mem3/issues/702)) ([1e39292](https://github.com/fg-labs/bwa-mem3/commit/1e39292e29cc84ea1069a2ea009c91bed6340c88))

## [0.16.0](https://github.com/fg-labs/bwa-mem3/compare/v0.15.1...v0.16.0) (2026-11-02)


### Features

* **meth:** accept --meth=5base for Illumina 5-base libraries ([#650](https://github.com/fg-labs/bwa-mem3/issues/650)) ([bcc70d8](https://github.com/fg-labs/bwa-mem3/commit/bcc70d892825eea81e3cfc23ba55e6cd9ef44c15))
* **meth:** add --meth-context cpg to mem ([#663](https://github.com/fg-labs/bwa-mem3/issues/663)) ([89573bb](https://github.com/fg-labs/bwa-mem3/commit/89573bbb9f09d1b444430c6209661059844a2d45))


### Bug Fixes

* **build:** ignore -O and -DNDEBUG injected through CPPFLAGS ([#640](https://github.com/fg-labs/bwa-mem3/issues/640)) ([5947e20](https://github.com/fg-labs/bwa-mem3/commit/5947e20088b253805d97d64656c1dd6de17d8aba))
* **cli:** reject a negative or oversized -w band width at parse ([#630](https://github.com/fg-labs/bwa-mem3/issues/630)) ([523975c](https://github.com/fg-labs/bwa-mem3/commit/523975c5737540fac65de9af2dd27d47e25f0d7f))
* **extend:** keep a negative seed score off the 8-bit banded extension kernels ([#667](https://github.com/fg-labs/bwa-mem3/issues/667)) ([e2b046f](https://github.com/fg-labs/bwa-mem3/commit/e2b046f9eb3ab2e59d36b0f92b1da67caf6efc8f))
* **extend:** keep the second seed prefetch hint inside a short seed array ([#628](https://github.com/fg-labs/bwa-mem3/issues/628)) ([df33b89](https://github.com/fg-labs/bwa-mem3/commit/df33b89ebf93ad079bdb3f2eb90290a055060edd))
* **kswv:** always write score2 and bound the 8-bit tier by the largest substitution score ([#633](https://github.com/fg-labs/bwa-mem3/issues/633)) ([5d55798](https://github.com/fg-labs/bwa-mem3/commit/5d55798aec0b2c905f36c61c047e30a91794d219))
* **kswv:** give the x86 8-bit query pad a code no query byte can hold, and match the AVX-512BW 16-bit table to the other tiers ([#636](https://github.com/fg-labs/bwa-mem3/issues/636)) ([ab7c044](https://github.com/fg-labs/bwa-mem3/commit/ab7c0446201dfad1b07e4f7f3c058e23b2bd161a))
* **mem:** report a missing input before the index load ([#645](https://github.com/fg-labs/bwa-mem3/issues/645)) ([ea3fb47](https://github.com/fg-labs/bwa-mem3/commit/ea3fb47db46332fdb2675e4ff9d659347c5c773e))
* **meth:** let the last --meth choose the chemistry ([#671](https://github.com/fg-labs/bwa-mem3/issues/671)) ([79f7217](https://github.com/fg-labs/bwa-mem3/commit/79f7217f1f8964cff29d1b6ee1cf18c5b6a615c9))
* **meth:** pair no region with a negative score ([#659](https://github.com/fg-labs/bwa-mem3/issues/659)) ([ba3d2c0](https://github.com/fg-labs/bwa-mem3/commit/ba3d2c050c5796b0ae5df3164a20e5d79f25ee21))
* reject scorings the aligner cannot carry ([#634](https://github.com/fg-labs/bwa-mem3/issues/634)) ([1a31b60](https://github.com/fg-labs/bwa-mem3/commit/1a31b601d26975ace25e431e172097993d1b5c26))
* report corrupt index, bad -T and stream/pthread failures as errors ([#649](https://github.com/fg-labs/bwa-mem3/issues/649)) ([3acc95a](https://github.com/fg-labs/bwa-mem3/commit/3acc95a4ce641be67be24ac0681566b78027951c))
* **rescue:** keep the anchor table's empty marker outside the k-mer code space at --rescue-kmer=16 ([#631](https://github.com/fg-labs/bwa-mem3/issues/631)) ([735e685](https://github.com/fg-labs/bwa-mem3/commit/735e685d66550316c6417934d2a17a22f093d6c3))
* score a read base '-' as N on every path and tier ([#639](https://github.com/fg-labs/bwa-mem3/issues/639)) ([4ba55bb](https://github.com/fg-labs/bwa-mem3/commit/4ba55bb0c148168132e7c5ba771498bef355a833))


### Performance

* **bam:** stream the last batch's records at --bam=0 ([#652](https://github.com/fg-labs/bwa-mem3/issues/652)) ([1b48b8f](https://github.com/fg-labs/bwa-mem3/commit/1b48b8f3f591149adb479a671f65312320a73cf2))
* **bntseq:** write window tails as 16-base pieces at any base phase ([#661](https://github.com/fg-labs/bwa-mem3/issues/661)) ([0497a37](https://github.com/fg-labs/bwa-mem3/commit/0497a377c16997955a3b6d5b497f36f0f43f9e31))
* **bsw8:** capture the AVX2 8-bit banded-SW query end with a per-row sentinel ([#666](https://github.com/fg-labs/bwa-mem3/issues/666)) ([63445e0](https://github.com/fg-labs/bwa-mem3/commit/63445e0ee75612a8f3eb438126735acc82abf39d))
* **bsw:** keep the AVX-512BW 8-bit extension in a biased signed domain ([#647](https://github.com/fg-labs/bwa-mem3/issues/647)) ([65cb0c1](https://github.com/fg-labs/bwa-mem3/commit/65cb0c18502b15321dce816a5da3ca328312c404))
* **chain:** force the per-seed chaining helpers inline into mem_chain_seeds ([#664](https://github.com/fg-labs/bwa-mem3/issues/664)) ([a5f5987](https://github.com/fg-labs/bwa-mem3/commit/a5f5987d2cb7b0132d92d907a2839e79a8f0666b))
* **chain:** pack the flat chaining index into one (pos, chain index) key array ([#642](https://github.com/fg-labs/bwa-mem3/issues/642)) ([b5a4449](https://github.com/fg-labs/bwa-mem3/commit/b5a4449d57f306961feaa1279d944e5dd8b6b184))
* **chain:** read the filter's survivors through contiguous records on x86-64 ([#669](https://github.com/fg-labs/bwa-mem3/issues/669)) ([1e2b0d2](https://github.com/fg-labs/bwa-mem3/commit/1e2b0d2edc33a83cd039d79a97fe9405d4f9260a))
* **ext:** pack 8-bit extension lane groups by query length ([#681](https://github.com/fg-labs/bwa-mem3/issues/681)) ([66b3865](https://github.com/fg-labs/bwa-mem3/commit/66b38652f7a547427dbccd9f03f7b4d9526f7de8))
* **ext:** partition extension pairs into tiers instead of sorting them ([#680](https://github.com/fg-labs/bwa-mem3/issues/680)) ([f309f21](https://github.com/fg-labs/bwa-mem3/commit/f309f21b1a1edc596073c3e3ad1a5186d261ff1d))
* **fmi:** compare unique matches with the text and keep their position for SA lookup ([#670](https://github.com/fg-labs/bwa-mem3/issues/670)) ([8a3b2e5](https://github.com/fg-labs/bwa-mem3/commit/8a3b2e54ac193d47898403912183608e9d9aeecb))
* **fmi:** drop the cross-slot T1 look-ahead from the seeding drivers ([#676](https://github.com/fg-labs/bwa-mem3/issues/676)) ([2380aa4](https://github.com/fg-labs/bwa-mem3/commit/2380aa4424444906b214ed25a7139542e2c70eb0))
* **fmi:** keep the backward step's loop invariants in registers ([#677](https://github.com/fg-labs/bwa-mem3/issues/677)) ([adf0d41](https://github.com/fg-labs/bwa-mem3/commit/adf0d41b17ab150b8ade411250d7c4ebdedde7f3))
* **fmi:** reuse the SMEM pass's first walk for the bwtSeed pass ([#674](https://github.com/fg-labs/bwa-mem3/issues/674)) ([3ff7709](https://github.com/fg-labs/bwa-mem3/commit/3ff77099038e922e033d38609d9b5f746d61cf77))
* **fmi:** select the SA walk's BWT symbol without a branch on x86 ([#679](https://github.com/fg-labs/bwa-mem3/issues/679)) ([6b8bfba](https://github.com/fg-labs/bwa-mem3/commit/6b8bfbadf0c7fc71423030bb4078e96f5fef290a))
* **fmi:** take the seeding walks' first steps from a jump table ([#672](https://github.com/fg-labs/bwa-mem3/issues/672)) ([5a699fe](https://github.com/fg-labs/bwa-mem3/commit/5a699fea9fcece5dd3d3428ebf8df135629e5d55))
* **fmi:** write the forward phase's prev[] entries downward ([#678](https://github.com/fg-labs/bwa-mem3/issues/678)) ([aa0b4b4](https://github.com/fg-labs/bwa-mem3/commit/aa0b4b415d8c2946a58e5de2288ad2380e376249))
* **ksw:** give the x86 wavefront kernels the NEON kernels' boundary handling ([#651](https://github.com/fg-labs/bwa-mem3/issues/651)) ([4d66f15](https://github.com/fg-labs/bwa-mem3/commit/4d66f15e420749b8d4875d1e88230056c70b3e4e))
* **kswv:** keep the column rails and the u8 query SoA apart modulo 4 KiB ([#658](https://github.com/fg-labs/bwa-mem3/issues/658)) ([e37c5c6](https://github.com/fg-labs/bwa-mem3/commit/e37c5c6b357d630f9eec0c08bc55c7aeb62c3cb2))
* **kswv:** sweep two target rows per column in the AVX-512BW u8 FScan kernel ([#646](https://github.com/fg-labs/bwa-mem3/issues/646)) ([1336807](https://github.com/fg-labs/bwa-mem3/commit/133680734fe7402229f8636e4628f9a10326c308))
* **kswv:** take the u8 column split over a partial group's real lanes ([#668](https://github.com/fg-labs/bwa-mem3/issues/668)) ([c0901ac](https://github.com/fg-labs/bwa-mem3/commit/c0901ace22d4d8a9f9ef1134bdcb96c366c98d65))
* **mem:** skip the seedcov recount when MAPQ does not read it ([#641](https://github.com/fg-labs/bwa-mem3/issues/641)) ([6c2cd79](https://github.com/fg-labs/bwa-mem3/commit/6c2cd79f06a937ff962eeb4baa7d996568c71e3c))
* **pair:** keep a sorted mate rb index across the _post rescue calls ([#643](https://github.com/fg-labs/bwa-mem3/issues/643)) ([4702472](https://github.com/fg-labs/bwa-mem3/commit/470247264b32bdf0b4e3d391a864914932858229))
* **pair:** vectorize the in-place reverse of the rescue prefixes ([#644](https://github.com/fg-labs/bwa-mem3/issues/644)) ([14429df](https://github.com/fg-labs/bwa-mem3/commit/14429dff9380e1d9a9855d5f5a39bc8e5b47d543))
* **profiling:** resolve the rdtsc tick rate at report time, not with a start-up sleep ([#662](https://github.com/fg-labs/bwa-mem3/issues/662)) ([fcbffba](https://github.com/fg-labs/bwa-mem3/commit/fcbffba0b66c0c62b08221c8ae64faa359db720e))
* **shm:** request transparent huge pages for the shm index segment ([#657](https://github.com/fg-labs/bwa-mem3/issues/657)) ([8ea2e56](https://github.com/fg-labs/bwa-mem3/commit/8ea2e56163496a0d92e5fcaa774c858321485835))
* **smem:** sort SMEMs on 16-byte (key, index) pairs ([#648](https://github.com/fg-labs/bwa-mem3/issues/648)) ([a41dc32](https://github.com/fg-labs/bwa-mem3/commit/a41dc323e659166958f09d256f5b775a27d4c919))
* vectorize byte reversal and the bwa_gen_cigar4 M-op scan ([#660](https://github.com/fg-labs/bwa-mem3/issues/660)) ([530f7cc](https://github.com/fg-labs/bwa-mem3/commit/530f7ccabae6ccc54760e1d20b8c8f58a34ea81e))
* **xa:** build only the XA strings a pair emits and reuse duplicate hits ([#653](https://github.com/fg-labs/bwa-mem3/issues/653)) ([9cef616](https://github.com/fg-labs/bwa-mem3/commit/9cef6164553bfb8a6a68c87c06a09c0bfe8d0e3f))


### Refactoring

* **smem:** check finish()'s match count and make LockstepParked's state read-only ([#629](https://github.com/fg-labs/bwa-mem3/issues/629)) ([24a2c92](https://github.com/fg-labs/bwa-mem3/commit/24a2c92abc14c321b3d042c1f80a50aa1ae39480))


### Documentation

* **readme:** update performance tables for v0.15.1 ([#635](https://github.com/fg-labs/bwa-mem3/issues/635)) ([4cb767a](https://github.com/fg-labs/bwa-mem3/commit/4cb767acb6003ddc5f1869c51e5bf47975618ca1))
* **rescue:** record the AVX-512BW rescue gates' re-measure after the two-row kswv sweep ([#665](https://github.com/fg-labs/bwa-mem3/issues/665)) ([5b64bd6](https://github.com/fg-labs/bwa-mem3/commit/5b64bd680f2f8f0adb3e5f8f0935dc32a7136dcd))

## [0.15.1](https://github.com/fg-labs/bwa-mem3/compare/v0.15.0...v0.15.1) (2026-10-24)


### Performance

* **bsw8:** fewer vector operations per cell in the 128-bit 8-bit banded-SW loops ([#616](https://github.com/fg-labs/bwa-mem3/issues/616)) ([1cbbe9b](https://github.com/fg-labs/bwa-mem3/commit/1cbbe9b0c100e1dad5163e1c64e953c410e26969))
* **bsw8:** fold the query-end capture's row-invariant terms into a sentinel ([#603](https://github.com/fg-labs/bwa-mem3/issues/603)) ([05a3bfc](https://github.com/fg-labs/bwa-mem3/commit/05a3bfc61acab87ec314bd8ae1c53c8b91f3b481))
* **chain:** grow chains in a per-read seed pool instead of a heap array per chain ([#614](https://github.com/fg-labs/bwa-mem3/issues/614)) ([bbf2230](https://github.com/fg-labs/bwa-mem3/commit/bbf22301884e970a1d24ea9b0dfcf6ac9130dc76))
* **chain:** prefetch the contig test's pos2rid bucket a few hits ahead ([#602](https://github.com/fg-labs/bwa-mem3/issues/602)) ([6583625](https://github.com/fg-labs/bwa-mem3/commit/6583625d59d68b0dd8fbdb13ad5164c428470c90))
* **chain:** prefetch the next read's chain list in the chain filter pass ([#624](https://github.com/fg-labs/bwa-mem3/issues/624)) ([44d1dfe](https://github.com/fg-labs/bwa-mem3/commit/44d1dfe8bedd9fd64219c1e023a254448d4acc92))
* decide the seed-SW screen's length test once per read ([#611](https://github.com/fg-labs/bwa-mem3/issues/611)) ([5b54a81](https://github.com/fg-labs/bwa-mem3/commit/5b54a81c76074a7b02ad4e5f24804fc535e4691e))
* **extend:** prefetch the extension driver's cold loads ([#625](https://github.com/fg-labs/bwa-mem3/issues/625)) ([7e69299](https://github.com/fg-labs/bwa-mem3/commit/7e69299c0b3853f88cc1125b45de8b8a5d217d2f))
* **fmi:** defer the SA sample read to the lane's next visit ([#595](https://github.com/fg-labs/bwa-mem3/issues/595)) ([37918cf](https://github.com/fg-labs/bwa-mem3/commit/37918cfab733a9d3109fc1bd505da907eab8a576))
* **fmi:** prefetch the first backward step's occurrence blocks in ls_prepare_backward ([#600](https://github.com/fg-labs/bwa-mem3/issues/600)) ([3d51f88](https://github.com/fg-labs/bwa-mem3/commit/3d51f88051488e31f8a223fdad5fe213e8cde52d))
* **fmi:** walk 48 compressed-SA rows at once on non-x86 builds (was 20) ([#618](https://github.com/fg-labs/bwa-mem3/issues/618)) ([fa966c5](https://github.com/fg-labs/bwa-mem3/commit/fa966c58a7f735ff7bf3fb7b2abc3e58afb575d6))
* **ksw:** band-edge fast path and incremental ring slots in the NEON ksw_global2 kernels, table-lookup query profile in the scalar fill ([#617](https://github.com/fg-labs/bwa-mem3/issues/617)) ([ce0ddf7](https://github.com/fg-labs/bwa-mem3/commit/ce0ddf72d0a7f57a31d5deeed7ccdee3ce9672ca))
* **ksw:** faster NEON wavefront ksw_global2 kernels, int16 route from w = 5 ([#604](https://github.com/fg-labs/bwa-mem3/issues/604)) ([3661c0b](https://github.com/fg-labs/bwa-mem3/commit/3661c0ba35501db375b4e06f005a12107165e2b4))
* **ksw:** tighten the scalar ksw_global2 fill and traceback for narrow bands ([#596](https://github.com/fg-labs/bwa-mem3/issues/596)) ([2394b4e](https://github.com/fg-labs/bwa-mem3/commit/2394b4ee10f4d206798cd60ee6d99f6a8056e25e))
* **kswv:** skip the score gather in all-pad query columns; rescan query-end blocks last to first ([#620](https://github.com/fg-labs/bwa-mem3/issues/620)) ([5038c99](https://github.com/fg-labs/bwa-mem3/commit/5038c99a50013bdb834c71fb0f8c2a21a6295a21))
* **kswv:** visit only candidate rows in the u8 score2/te2 scan ([#606](https://github.com/fg-labs/bwa-mem3/issues/606)) ([4f79983](https://github.com/fg-labs/bwa-mem3/commit/4f79983a184490a66e0ce648fa25ee8bcb7c1052))
* **mem:** build no MD string for the XA hits' alignments ([#612](https://github.com/fg-labs/bwa-mem3/issues/612)) ([99afbbb](https://github.com/fg-labs/bwa-mem3/commit/99afbbbb7e0d514f203afe6ffca3bb8fbd64af80))
* **mem:** one pass and an in-place move for the rescue dedup insert1 path ([#599](https://github.com/fg-labs/bwa-mem3/issues/599)) ([6aa0574](https://github.com/fg-labs/bwa-mem3/commit/6aa05743b09e10cf5eae28692cca27ed415e4411))
* **mem:** scan the single-insert dedup's two halves and find b's slot by binary search ([#619](https://github.com/fg-labs/bwa-mem3/issues/619)) ([422152b](https://github.com/fg-labs/bwa-mem3/commit/422152b32c1c0e71888878d097689948221ea98e))
* **mem:** sort (key, index) pairs in the primary-marking sorts ([#597](https://github.com/fg-labs/bwa-mem3/issues/597)) ([99c7015](https://github.com/fg-labs/bwa-mem3/commit/99c7015685abd5f15d4f45c45b496ffaaf5e5ccb))
* **pe:** give each mate its own SAM buffer instead of strdup'ing mate 1 ([#605](https://github.com/fg-labs/bwa-mem3/issues/605)) ([ab5dcf0](https://github.com/fg-labs/bwa-mem3/commit/ab5dcf0053cc9c2221b3cdc8cec9bd5ebe64f96d))
* **rescue:** fewer vector ops around the NEON band kernel and in the filter's whole hit blocks ([#623](https://github.com/fg-labs/bwa-mem3/issues/623)) ([f17f55f](https://github.com/fg-labs/bwa-mem3/commit/f17f55fe4f83d710cb169864f7b5893b71e923f0))
* **rescue:** group pass-1 band lanes by exact width instead of the width class ([#615](https://github.com/fg-labs/bwa-mem3/issues/615)) ([2c3eb7a](https://github.com/fg-labs/bwa-mem3/commit/2c3eb7a8174c43f88167b79b971860db1c3c38ba))
* **rescue:** order the rescue batch by (len1, index) keys and gather once ([#613](https://github.com/fg-labs/bwa-mem3/issues/613)) ([c008c6e](https://github.com/fg-labs/bwa-mem3/commit/c008c6edfae9bf536f938b4e8daa13bba418fb8a))
* **rescue:** test the mate skip set as four rb intervals, reuse it in post, index repeat lists ([#607](https://github.com/fg-labs/bwa-mem3/issues/607)) ([fbdd475](https://github.com/fg-labs/bwa-mem3/commit/fbdd4752efa7bef1f09d5ecb6e10a5c266a82a4c))
* skip the pos2rid lookup in window fetches whose contig is known ([#609](https://github.com/fg-labs/bwa-mem3/issues/609)) ([bda948f](https://github.com/fg-labs/bwa-mem3/commit/bda948f4a34c69398406e4f9a7b4c2f2cf29fbcb))
* **smem:** refill a lockstep SMEM slot as soon as its read finishes ([#626](https://github.com/fg-labs/bwa-mem3/issues/626)) ([088b814](https://github.com/fg-labs/bwa-mem3/commit/088b814d22ae5006c9f2cf96243bc55957be0241))
* write each batch's SAM records while its last compute pass runs ([#610](https://github.com/fg-labs/bwa-mem3/issues/610)) ([2383c37](https://github.com/fg-labs/bwa-mem3/commit/2383c378cb78ddbe68228606538ed4e7ab647bd8))


### Documentation

* drop references to an unpublished TAPS report ([#601](https://github.com/fg-labs/bwa-mem3/issues/601)) ([c3f5e45](https://github.com/fg-labs/bwa-mem3/commit/c3f5e45ffc61f9354fabf347bcbf8d60104fa0cf))
* **readme:** update performance tables for v0.15.0 ([#593](https://github.com/fg-labs/bwa-mem3/issues/593)) ([33ad09d](https://github.com/fg-labs/bwa-mem3/commit/33ad09d658757d732d3cb3cbf31de4d2e2571a74))

## [0.15.0](https://github.com/fg-labs/bwa-mem3/compare/v0.14.1...v0.15.0) (2026-10-14)


### Features

* **mem:** warn when THP-eligible memory falls back to 4 KB pages ([#587](https://github.com/fg-labs/bwa-mem3/issues/587)) ([45b98ea](https://github.com/fg-labs/bwa-mem3/commit/45b98eabf49bbec05b87939472ccc9f5a4d630e2))


### Bug Fixes

* **index:** page-align the MADV_HUGEPAGE range for the index arrays ([#589](https://github.com/fg-labs/bwa-mem3/issues/589)) ([33ef595](https://github.com/fg-labs/bwa-mem3/commit/33ef5950f143b12e828199c75339f655730a560b))


### Performance

* drop coin-flip branches in chaining, ungapped extension and seeding ([#584](https://github.com/fg-labs/bwa-mem3/issues/584)) ([b83cffd](https://github.com/fg-labs/bwa-mem3/commit/b83cffdaf60b04a62fb0e36f9a671bbb373048eb))
* find the lockstep flush slot directly; branchless pdqsort for unique-result sorts ([#586](https://github.com/fg-labs/bwa-mem3/issues/586)) ([ce4b196](https://github.com/fg-labs/bwa-mem3/commit/ce4b19631bd825615e39358d31fa125c9f10c049))
* **mem:** keep the kt_for pool busy through each chunk's serial tail ([#590](https://github.com/fg-labs/bwa-mem3/issues/590)) ([023b1e4](https://github.com/fg-labs/bwa-mem3/commit/023b1e4242f1513048da5702bda1efae5bea1a77))
* **seeding:** default both lockstep widths to 32 on AMD Zen 5 ([#588](https://github.com/fg-labs/bwa-mem3/issues/588)) ([b19b55e](https://github.com/fg-labs/bwa-mem3/commit/b19b55ea623c65563da8c9fc7feb9547e54a5e34))


### Documentation

* **readme:** update performance tables for v0.14.1 ([#583](https://github.com/fg-labs/bwa-mem3/issues/583)) ([a5bf0a3](https://github.com/fg-labs/bwa-mem3/commit/a5bf0a306553134c98bddc8953c0bc6577d01a67))

## [0.14.1](https://github.com/fg-labs/bwa-mem3/compare/v0.14.0...v0.14.1) (2026-10-11)


### Bug Fixes

* discover an external `time` command from the path ([#560](https://github.com/fg-labs/bwa-mem3/issues/560)) ([51cb47d](https://github.com/fg-labs/bwa-mem3/commit/51cb47d12fc0bc54d90edb3d020b3251f162d471))
* **extension:** keep the 8-bit z-drop gates exact at huge gap extends ([#579](https://github.com/fg-labs/bwa-mem3/issues/579)) ([f34c1a4](https://github.com/fg-labs/bwa-mem3/commit/f34c1a4aa01d00393956ce054a1a623dd8660c41))
* **extension:** make banded-SW results independent of the SIMD lane group ([#565](https://github.com/fg-labs/bwa-mem3/issues/565)) ([10bd8c2](https://github.com/fg-labs/bwa-mem3/commit/10bd8c2e23811f18e04ba9e1d162c9a7df09e5dd))


### Performance

* **cigar:** certify a narrower CIGAR band for unequal-length regions ([#580](https://github.com/fg-labs/bwa-mem3/issues/580)) ([0af2d66](https://github.com/fg-labs/bwa-mem3/commit/0af2d66faed0661b213ab63df1d6d9e11310406c))
* **cigar:** run equal-length CIGAR alignments in a certified band ([#575](https://github.com/fg-labs/bwa-mem3/issues/575)) ([9e92470](https://github.com/fg-labs/bwa-mem3/commit/9e92470ad3b58a1c3ab819e17708227536bbbda3))
* **extension:** batch the AVX-512BW lane-compaction moves ([#569](https://github.com/fg-labs/bwa-mem3/issues/569)) ([eb13d46](https://github.com/fg-labs/bwa-mem3/commit/eb13d469e7b803982ab6cadd4c230e5a6ef9a1ca))
* **extension:** batch the NEON lane-compaction moves a column at a time ([#568](https://github.com/fg-labs/bwa-mem3/issues/568)) ([c4bb950](https://github.com/fg-labs/bwa-mem3/commit/c4bb95059d8f9280a780778b3d80bbfcab05f223))
* **extension:** build the SoA pack's boundary tile with vector loads ([#581](https://github.com/fg-labs/bwa-mem3/issues/581)) ([68b48ca](https://github.com/fg-labs/bwa-mem3/commit/68b48ca0fb131e96647afbe48cf2e5595cbbd93e))
* **extension:** compact finished lanes out of the 8-bit extension kernel ([#566](https://github.com/fg-labs/bwa-mem3/issues/566)) ([56cf542](https://github.com/fg-labs/bwa-mem3/commit/56cf5420fc2391778f43545a349dee94ecfaa13c))
* **extension:** compact finished lanes out of the AVX2 8-bit extension kernel ([#567](https://github.com/fg-labs/bwa-mem3/issues/567)) ([87f02ef](https://github.com/fg-labs/bwa-mem3/commit/87f02efdf19a44b91eaac64bba5ee64a40f86763))
* **extension:** cut the per-row overhead of the NEON 8-bit extension kernel ([#564](https://github.com/fg-labs/bwa-mem3/issues/564)) ([3e8c512](https://github.com/fg-labs/bwa-mem3/commit/3e8c512d67fb74431d78710e6319450ef4c7127f))
* **extension:** record the band narrowing in the NEON 8-bit cell loops ([#582](https://github.com/fg-labs/bwa-mem3/issues/582)) ([1edb724](https://github.com/fg-labs/bwa-mem3/commit/1edb724972f1fde0ae64c62f0fec62d08d3d36e2))
* **extension:** reverse the left extension windows 16 bytes at a time on NEON ([#574](https://github.com/fg-labs/bwa-mem3/issues/574)) ([d66b3a2](https://github.com/fg-labs/bwa-mem3/commit/d66b3a2849b4eb97fd6def12e5828c47dfdea861))
* **extension:** software-pipeline the NEON 8-bit extension column loops ([#573](https://github.com/fg-labs/bwa-mem3/issues/573)) ([48256a8](https://github.com/fg-labs/bwa-mem3/commit/48256a846dee9059e0b86baaafd8a48ab26b1a7c))
* **kswv:** software-pipeline the NEON u8 FScan two-row sweep ([#562](https://github.com/fg-labs/bwa-mem3/issues/562)) ([2ef8e00](https://github.com/fg-labs/bwa-mem3/commit/2ef8e004eff3730b7cac84ffbedc134895e162de))
* **pair:** branch-free mate-rescue orientation check on x86 ([#571](https://github.com/fg-labs/bwa-mem3/issues/571)) ([bd07ed3](https://github.com/fg-labs/bwa-mem3/commit/bd07ed38f343227aa9a74505c5ff1dcdab2334ce))
* **rescue:** band more pass-0 rescue jobs on NEON (cost gate 85 -&gt; 100) ([#572](https://github.com/fg-labs/bwa-mem3/issues/572)) ([8196707](https://github.com/fg-labs/bwa-mem3/commit/819670707342420a1f81d5adc44afbb919c09a8f))
* **rescue:** software-pipeline the NEON two-row band kernel ([#561](https://github.com/fg-labs/bwa-mem3/issues/561)) ([bab1352](https://github.com/fg-labs/bwa-mem3/commit/bab1352874d6e311422054a22c8764d428882353))


### Refactoring

* **extension:** let the compiler vectorize the reversed left-window copy ([#576](https://github.com/fg-labs/bwa-mem3/issues/576)) ([e9c866b](https://github.com/fg-labs/bwa-mem3/commit/e9c866b1f0df516e1cc341858403c532ea821f79))


### Documentation

* **readme:** update performance tables for v0.14.0 ([#557](https://github.com/fg-labs/bwa-mem3/issues/557)) ([9d962a9](https://github.com/fg-labs/bwa-mem3/commit/9d962a9df37aa21f728e1683eaf28767cafe3963))

## [0.14.0](https://github.com/fg-labs/bwa-mem3/compare/v0.13.0...v0.14.0) (2026-10-03)


### ⚠ BREAKING CHANGES

* **meth:** under --meth, MD now lists bisulfite conversions, so it no longer matches bwameth.py's MD. NM is unchanged, so it is now smaller than the edit count MD and CIGAR imply. samtools calmd now leaves MD as is and flags only NM, which it and Picard ValidateSamFile already flagged before.

### Features

* **rescue:** exact rescue pruning and banding at general scoring and under --meth ([#541](https://github.com/fg-labs/bwa-mem3/issues/541)) ([4054988](https://github.com/fg-labs/bwa-mem3/commit/4054988b94186808a8a4883ab8e05021addbe88c))


### Bug Fixes

* **extension:** give the exact retry ladder upstream's two rungs ([#543](https://github.com/fg-labs/bwa-mem3/issues/543)) ([c4247b6](https://github.com/fg-labs/bwa-mem3/commit/c4247b6bc08574a42cf7cfa25237e789bf746a0f))
* **extension:** keep a negative-h0 lane's score independent of its SIMD group ([#528](https://github.com/fg-labs/bwa-mem3/issues/528)) ([77b9e58](https://github.com/fg-labs/bwa-mem3/commit/77b9e58a9b5dd4345b757cd979f8d29750c64381))
* **extension:** make the ungapped HIT commit match the extension kernel ([#544](https://github.com/fg-labs/bwa-mem3/issues/544)) ([0187563](https://github.com/fg-labs/bwa-mem3/commit/0187563e383a52bf806a4dd6772e058873e6b0f7))
* **extension:** stage a chain's windows once, not once per seed ([#524](https://github.com/fg-labs/bwa-mem3/issues/524)) ([8119423](https://github.com/fg-labs/bwa-mem3/commit/81194237bee1700cd7ff78f64b6ed8985458b7d4))
* **extension:** stop the exact retry ladder only on its own test ([#540](https://github.com/fg-labs/bwa-mem3/issues/540)) ([cfc7d66](https://github.com/fg-labs/bwa-mem3/commit/cfc7d66c3cf0d19297b92d674ed763e8b587f01b))
* **index:** give each parallel index-load worker its own file descriptor ([#552](https://github.com/fg-labs/bwa-mem3/issues/552)) ([f6c8744](https://github.com/fg-labs/bwa-mem3/commit/f6c87448ceb38e68f0b7917bde30720fc658582b))
* **mem:** reject a negative -O gap-open penalty at parse ([#554](https://github.com/fg-labs/bwa-mem3/issues/554)) ([2445542](https://github.com/fg-labs/bwa-mem3/commit/244554232021a6de6ddcf2d634a674e81f058763))
* **meth:** copy a read's original bases whole instead of with strdup ([#526](https://github.com/fg-labs/bwa-mem3/issues/526)) ([51ceed7](https://github.com/fg-labs/bwa-mem3/commit/51ceed7531e1d843dd2dd743ad95931c385873ca))
* **meth:** give a rescued mate its own strand when the anchor is reverse ([#553](https://github.com/fg-labs/bwa-mem3/issues/553)) ([952c211](https://github.com/fg-labs/bwa-mem3/commit/952c2111f546e543d8a30f3d042f57abc62a7866))
* **meth:** keep MD literal under --meth so it lists conversions ([#550](https://github.com/fg-labs/bwa-mem3/issues/550)) ([f0cb34a](https://github.com/fg-labs/bwa-mem3/commit/f0cb34a2dbf5e79fbc799f7524afd81bdb27e669))
* prevent self-recursive calloc in allocator tests under GCC -O2+ ([#551](https://github.com/fg-labs/bwa-mem3/issues/551)) ([86a6111](https://github.com/fg-labs/bwa-mem3/commit/86a61118063915d27c11cb6d403bd92e8e6ca131))


### Performance

* **chain:** run-length ungapped walk, pass-3 kept-set index, flat chaining index ([#531](https://github.com/fg-labs/bwa-mem3/issues/531)) ([15c44ea](https://github.com/fg-labs/bwa-mem3/commit/15c44eaa52e45a1c51c1a7cf406e139b31fd87a7))
* **compat:** let --compat use the contained-seed extension skip ([#545](https://github.com/fg-labs/bwa-mem3/issues/545)) ([204acc5](https://github.com/fg-labs/bwa-mem3/commit/204acc5615f938b450f7085908f4c5d94ab08c69))
* **kswv:** 11-op rescue cell on every kswv tier, faster NEON rescue filter, two-row banded kernel ([#536](https://github.com/fg-labs/bwa-mem3/issues/536)) ([c13c602](https://github.com/fg-labs/bwa-mem3/commit/c13c6023e67ea4139c5a606c645660480cd7abe8))
* **mem:** never purge mimalloc pages by default ([#523](https://github.com/fg-labs/bwa-mem3/issues/523)) ([5ce3f1e](https://github.com/fg-labs/bwa-mem3/commit/5ce3f1ec528f4ca7f510444b90b4fe9b8aa31f36))
* **pair:** convert the no-pairing anchor region once ([#525](https://github.com/fg-labs/bwa-mem3/issues/525)) ([28df96b](https://github.com/fg-labs/bwa-mem3/commit/28df96b36778458bf08ad3aa2ec5a56b4e91bdb1))
* **profiling:** stop worker threads sharing tprof cache lines ([#522](https://github.com/fg-labs/bwa-mem3/issues/522)) ([71c3814](https://github.com/fg-labs/bwa-mem3/commit/71c3814d5aed5de31cd8028d800cd59cad4ef48d))
* **rescue:** derive the run-constant rescue decisions once per run ([#555](https://github.com/fg-labs/bwa-mem3/issues/555)) ([9cb1a5b](https://github.com/fg-labs/bwa-mem3/commit/9cb1a5bd78a161153591e139eb8f0c2bb699809e))
* **rescue:** exact 5-mer pruning of mate-rescue windows and an 11-op NEON rescue cell ([#533](https://github.com/fg-labs/bwa-mem3/issues/533)) ([ce9a0b9](https://github.com/fg-labs/bwa-mem3/commit/ce9a0b9c5230605674a21f6c78d635e995537887))
* **rescue:** exact banded NEON DP for mate-rescue passes 0 and 1 ([#535](https://github.com/fg-labs/bwa-mem3/issues/535)) ([783516c](https://github.com/fg-labs/bwa-mem3/commit/783516c94a9017251aa21bea24bfc5284ca6df86))
* **rescue:** exact pruning and banding under --meth=taps, and the AVX-512BW signed-domain u8 cell ([#546](https://github.com/fg-labs/bwa-mem3/issues/546)) ([efc06d8](https://github.com/fg-labs/bwa-mem3/commit/efc06d8a55561c8e845312544b2f9d6cdba3cc80))
* **rescue:** exact pruning for 16-bit rescue jobs, a seed-length AVX-512 prune gate, and faster AVX2 kswv bodies ([#542](https://github.com/fg-labs/bwa-mem3/issues/542)) ([1537562](https://github.com/fg-labs/bwa-mem3/commit/1537562fd6b945f4a2614a75d899531dcbc0896e))
* **rescue:** exact pruning with K-mers up to 8 under --meth ([#556](https://github.com/fg-labs/bwa-mem3/issues/556)) ([a196487](https://github.com/fg-labs/bwa-mem3/commit/a196487a8c9b82fc06bfebe2ff23289966da0555))
* **rescue:** exact pruning with K-mers up to 8, an early B1 exit and a chained 5-mer prefilter ([#548](https://github.com/fg-labs/bwa-mem3/issues/548)) ([46156e0](https://github.com/fg-labs/bwa-mem3/commit/46156e055c344ffa1ab6d18e58ae6542f7e973b6))
* **rescue:** skip or incrementally apply the post-rescue dedup, reuse filter components in band planning, and rescue developer docs with a source lint ([#537](https://github.com/fg-labs/bwa-mem3/issues/537)) ([e4edc74](https://github.com/fg-labs/bwa-mem3/commit/e4edc74177aa904bbecdb8ba6776fbf941665dd6))
* **rescue:** x86 port of exact rescue pruning and the banded DP, on by default at -k 19 ([#538](https://github.com/fg-labs/bwa-mem3/issues/538)) ([c2812d7](https://github.com/fg-labs/bwa-mem3/commit/c2812d73df02416cd546df2f5a6a0702002f3819))
* **seed:** run the third-pass bwtseed lockstep at every thread count ([#530](https://github.com/fg-labs/bwa-mem3/issues/530)) ([a476eed](https://github.com/fg-labs/bwa-mem3/commit/a476eed6a03a2fe1fe10ae0dff4ad5a0709e2511))


### Refactoring

* **dedup-reads:** convert each read to 2-bit exactly once ([#534](https://github.com/fg-labs/bwa-mem3/issues/534)) ([87cf916](https://github.com/fg-labs/bwa-mem3/commit/87cf916effc84e1670be275c6b9801a78833ed2a))


### Documentation

* correct how other bisulfite aligners report NM/MD ([#549](https://github.com/fg-labs/bwa-mem3/issues/549)) ([7f2e407](https://github.com/fg-labs/bwa-mem3/commit/7f2e40767909f5d34e451b37205e5c8e46106035))
* **readme:** update performance tables for v0.13.0 ([#518](https://github.com/fg-labs/bwa-mem3/issues/518)) ([c28e989](https://github.com/fg-labs/bwa-mem3/commit/c28e989e0cc340902fcd1fbefcbecdb326c4e40f))
* route benchmark references through a single Benchmarks page ([#521](https://github.com/fg-labs/bwa-mem3/issues/521)) ([f3a72ac](https://github.com/fg-labs/bwa-mem3/commit/f3a72ac2ff4c5aafece990cf6d463f3c6833d14c))

## [0.13.0](https://github.com/fg-labs/bwa-mem3/compare/v0.12.0...v0.13.0) (2026-09-21)


### Features

* **bwamem_pair:** add mem_pair_resolve_batch_post and route the fused path through it ([#515](https://github.com/fg-labs/bwa-mem3/issues/515)) ([ea58288](https://github.com/fg-labs/bwa-mem3/commit/ea58288832461ffeaa28269d3b8d19a5182d68f6))
* **ext:** make byte-identical contained-seed extension skip the default (--keep-contained-ext to opt out) ([#512](https://github.com/fg-labs/bwa-mem3/issues/512)) ([5da118c](https://github.com/fg-labs/bwa-mem3/commit/5da118c8ec7d5502422a4c90103ead3b8e660bd6))
* **sa:** cross-read (k,s) SA-interval dedup with net-cycles auto controller ([#511](https://github.com/fg-labs/bwa-mem3/issues/511)) ([be7a9a2](https://github.com/fg-labs/bwa-mem3/commit/be7a9a2b17a2c91dc14c245b1f6690348faeeef2))
* **shm:** opt-in on-the-fly SA densification at stage time (-u/--threads) ([#510](https://github.com/fg-labs/bwa-mem3/issues/510)) ([297eefd](https://github.com/fg-labs/bwa-mem3/commit/297eefd744d72bcdfab7adb5c5be0d1b4833b31f))


### Bug Fixes

* **seed:** bounds-guard SMEM lockstep width at driver entry ([#516](https://github.com/fg-labs/bwa-mem3/issues/516)) ([35866bc](https://github.com/fg-labs/bwa-mem3/commit/35866bc85b863905eecaa599f9db7f73d45a6b0c))


### Performance

* **bns:** single-bucket fast path in bns_intv2rid (byte-identical) ([#508](https://github.com/fg-labs/bwa-mem3/issues/508)) ([c4fcd87](https://github.com/fg-labs/bwa-mem3/commit/c4fcd87f87f3631ad2862d86643d04bbbab48206))
* **index:** parallelize the .pac reference slurp at startup ([#517](https://github.com/fg-labs/bwa-mem3/issues/517)) ([abd7a88](https://github.com/fg-labs/bwa-mem3/commit/abd7a88a266371010852a5b073eb163876274bd0))
* **seed:** widen third-pass bwtseed lockstep to 24 (from 8) ([#514](https://github.com/fg-labs/bwa-mem3/issues/514)) ([a54d147](https://github.com/fg-labs/bwa-mem3/commit/a54d1472505086cc4db4ad6e903d3ad5d9dcac48))


### Refactoring

* remove scalar mate-rescue path; require AVX2+ on x86 ([#513](https://github.com/fg-labs/bwa-mem3/issues/513)) ([69cb206](https://github.com/fg-labs/bwa-mem3/commit/69cb206e9111ca3d7b8ea16f2939c945ee8310af))


### Documentation

* **readme:** update performance tables for v0.12.0 ([#506](https://github.com/fg-labs/bwa-mem3/issues/506)) ([54abbea](https://github.com/fg-labs/bwa-mem3/commit/54abbea98c926d79f961405eb05a416bb7a71ec1))

## [0.12.0](https://github.com/fg-labs/bwa-mem3/compare/v0.11.0...v0.12.0) (2026-09-13)


### Features

* **cli:** add --rescue-skip=false opt-out form ([#472](https://github.com/fg-labs/bwa-mem3/issues/472)) ([ba8422f](https://github.com/fg-labs/bwa-mem3/commit/ba8422f76e9993bcd2e1babd6158c12b90587cbc))
* **compat:** centralize the --compat divergence guard and add --compat-allow-divergent ([#477](https://github.com/fg-labs/bwa-mem3/issues/477)) ([b0be7d3](https://github.com/fg-labs/bwa-mem3/commit/b0be7d3ffd639ae05589c3782d6aacc41c421595))
* **fast:** fold the score-gated chain-extension cap into --fast (--extend-tie-frac 0.95 + --extend-csub) ([#269](https://github.com/fg-labs/bwa-mem3/issues/269)) ([e5bcb2f](https://github.com/fg-labs/bwa-mem3/commit/e5bcb2f6c277d5910a6319324e4e6aa8434930aa))
* **index:** bwamem3 index -u for runtime SA sampling ([#445](https://github.com/fg-labs/bwa-mem3/issues/445)) ([c55f3d9](https://github.com/fg-labs/bwa-mem3/commit/c55f3d966254dbeb62b3ea448df649709e4611da))
* **index:** fmi_seed_api facade for external seeding consumers ([#446](https://github.com/fg-labs/bwa-mem3/issues/446)) ([0e6ed0f](https://github.com/fg-labs/bwa-mem3/commit/0e6ed0fdfca9e91a2aeb0b74401f8790ebb3cf27))


### Bug Fixes

* **bam:** clamp nst_nt4_table index in meth SEQ restore; harden header-filter guard ([#463](https://github.com/fg-labs/bwa-mem3/issues/463)) ([314e66d](https://github.com/fg-labs/bwa-mem3/commit/314e66d8f81f5aad8135f588507bd9ae99aac841))
* **bandedSWA:** add symmetric ref/query length bounds guards to all wrappers ([#467](https://github.com/fg-labs/bwa-mem3/issues/467)) ([17ce8bc](https://github.com/fg-labs/bwa-mem3/commit/17ce8bcb82d10158540408cb1309f536f1a9e393))
* **bandedSWA:** weight the 16-bit z-drop drift by the gap-extend penalty ([#471](https://github.com/fg-labs/bwa-mem3/issues/471)) ([b8e8572](https://github.com/fg-labs/bwa-mem3/commit/b8e85720ea902f895bbb79e7560527d104ea5e06))
* **bandedSWA:** widen the qlen band-clamp reach so it can't overflow ([#468](https://github.com/fg-labs/bwa-mem3/issues/468)) ([c1e8e9e](https://github.com/fg-labs/bwa-mem3/commit/c1e8e9e06e0778add32d450c225da7ceba0c5d9e))
* **bwamem:** eliminate srtg realloc-aliasing bug + harden unchecked reallocs ([#457](https://github.com/fg-labs/bwa-mem3/issues/457)) ([6d4a858](https://github.com/fg-labs/bwa-mem3/commit/6d4a8586dbdbbc5dd3b496013df2d9795345b42a))
* **chain:** default path leaves the read unmapped when the weight filter drops every chain; docs state --compat per target ([#489](https://github.com/fg-labs/bwa-mem3/issues/489)) ([3954d65](https://github.com/fg-labs/bwa-mem3/commit/3954d6572d5f3204f5743ca1e5b7547af8e14d27))
* clamp -t to MAX_THREADS; concurrency and API hardening ([#454](https://github.com/fg-labs/bwa-mem3/issues/454)) ([c651aa5](https://github.com/fg-labs/bwa-mem3/commit/c651aa5d02ac33497c24f191cfbce81cd50d73b2))
* **cli:** memory-safety and input-handling correctness in the CLI/reader paths ([#459](https://github.com/fg-labs/bwa-mem3/issues/459)) ([741ffbe](https://github.com/fg-labs/bwa-mem3/commit/741ffbe9d31d26a9c6f6e6e59f4fa274462325ca))
* **cli:** reject trailing garbage and out-of-range bounds in -E/-I parsing ([#501](https://github.com/fg-labs/bwa-mem3/issues/501)) ([e27a108](https://github.com/fg-labs/bwa-mem3/commit/e27a108b41d4ad2e28006a6c8c2282a20ec6947b))
* fail-closed guards on reader/parser/IO error paths ([#451](https://github.com/fg-labs/bwa-mem3/issues/451)) ([c5dc86b](https://github.com/fg-labs/bwa-mem3/commit/c5dc86bbca815b9512686c978c563dbfb8769cfe))
* **fmi:** correct the SA sentinel offset in the prefetch lookup; fence the uncompressed SA accessors ([#469](https://github.com/fg-labs/bwa-mem3/issues/469)) ([9d2190f](https://github.com/fg-labs/bwa-mem3/commit/9d2190fce2d2466515b9fdbf95caac0fbd722572))
* **fmi:** fail-closed index validation, OOM and env-parse hardening ([#461](https://github.com/fg-labs/bwa-mem3/issues/461)) ([258de49](https://github.com/fg-labs/bwa-mem3/commit/258de4930b7e507fe327f076320ba36c067da72a))
* **index:** don't exit() from inside the emit_0123 OpenMP region ([#462](https://github.com/fg-labs/bwa-mem3/issues/462)) ([268cf78](https://github.com/fg-labs/bwa-mem3/commit/268cf78f0e067aa2cc4d055fe20ce4a9045c47c0))
* **index:** harden OOM and EOF error paths in index build and I/O wrappers ([#466](https://github.com/fg-labs/bwa-mem3/issues/466)) ([6234fb5](https://github.com/fg-labs/bwa-mem3/commit/6234fb52ace64357a8681cf2978c9b97dd743bea))
* **kopen:** harden pipe/URL input opener and reap producer exit status ([#458](https://github.com/fg-labs/bwa-mem3/issues/458)) ([ed61b5e](https://github.com/fg-labs/bwa-mem3/commit/ed61b5ecd5ef9e04d7568a5126881327a0f52b42))
* **mem:** free leaked input readers and read-memo scratch ([#502](https://github.com/fg-labs/bwa-mem3/issues/502)) ([4a93c7e](https://github.com/fg-labs/bwa-mem3/commit/4a93c7ebf51dcd7091f1711aa98daa812e7650c2))
* **nt4:** guard signed-char high-bit bytes; unify the nt4 re-encoding idiom ([#456](https://github.com/fg-labs/bwa-mem3/issues/456)) ([0de026e](https://github.com/fg-labs/bwa-mem3/commit/0de026e8a848444827bfd38d71d112eec63e046b))
* **numeric:** reject and guard divide-by-zero on -E 0 and -I mean,0 ([#460](https://github.com/fg-labs/bwa-mem3/issues/460)) ([c47de17](https://github.com/fg-labs/bwa-mem3/commit/c47de179191e1bac2df2fe5478b1cd86d4c03e6f))
* overflow / negative-size / OOM-false-positive guards ([#453](https://github.com/fg-labs/bwa-mem3/issues/453)) ([167f643](https://github.com/fg-labs/bwa-mem3/commit/167f643c330e72f961fee577ef1cd706cb93ae55))
* **reader:** fail loudly on a truncated gzip stream and guard over-long reads ([#464](https://github.com/fg-labs/bwa-mem3/issues/464)) ([5ea3150](https://github.com/fg-labs/bwa-mem3/commit/5ea3150dd295a50e2490208868df58ae877973ad))


### Performance

* **bam_rec_scratch:** grow scratch buffers geometrically; share the policy ([#455](https://github.com/fg-labs/bwa-mem3/issues/455)) ([de02336](https://github.com/fg-labs/bwa-mem3/commit/de0233633748a4022366c969b775d6ffe103693a))
* **bam:** parallelize --bam BGZF compression, auto-scaled from -t (--bam-threads) ([#474](https://github.com/fg-labs/bwa-mem3/issues/474)) ([378d231](https://github.com/fg-labs/bwa-mem3/commit/378d231bf4c8cca07bcd4b26fb66dd3e0b905d8a))
* **bandedSWA:** cache scoring-matrix LUTs in the constructor ([#476](https://github.com/fg-labs/bwa-mem3/issues/476)) ([6010149](https://github.com/fg-labs/bwa-mem3/commit/60101497ff8ed8ac22df03e0008a243fea8d227f))
* **bandedSWA:** NEON extension kernel throughput (tiled SoA transpose, 16-bit tidy-up, Apple-only epilogue gate) ([#480](https://github.com/fg-labs/bwa-mem3/issues/480)) ([0310628](https://github.com/fg-labs/bwa-mem3/commit/0310628fba7975884671144d1665ea444c5ed192))
* **chain:** prefetch the next chain's packed reference window ([#486](https://github.com/fg-labs/bwa-mem3/issues/486)) ([a8350aa](https://github.com/fg-labs/bwa-mem3/commit/a8350aa81c525ce61b263618a316e36041c4ccdd))
* **dedup:** incremental `re` sort for the mate-rescue dedup calls ([#500](https://github.com/fg-labs/bwa-mem3/issues/500)) ([bfb09e1](https://github.com/fg-labs/bwa-mem3/commit/bfb09e194db0445fd8d1ebb2395243b2054d94cd))
* **dedup:** incremental by-score sort for the mate-rescue dedup calls ([#498](https://github.com/fg-labs/bwa-mem3/issues/498)) ([99034b4](https://github.com/fg-labs/bwa-mem3/commit/99034b41c98a4695c9b5ba8166fa6c9385801818))
* **fmi:** branchless bit-plane test in the compressed-SA LF step (-0.6% CPU on Graviton4) ([#485](https://github.com/fg-labs/bwa-mem3/issues/485)) ([79d309a](https://github.com/fg-labs/bwa-mem3/commit/79d309a5bd71ed34491dfffc2a45c7572028f772))
* **fmi:** count the k-only backward step's occurrence bits in NEON registers; gate backwardExt against a scalar reference ([#482](https://github.com/fg-labs/bwa-mem3/issues/482)) ([33c57ac](https://github.com/fg-labs/bwa-mem3/commit/33c57ac0516bbf9701d05b06da6f540dd12f9482))
* **fmi:** default the compressed-SA resolver to 40 lanes on x86_64 ([#491](https://github.com/fg-labs/bwa-mem3/issues/491)) ([876cdab](https://github.com/fg-labs/bwa-mem3/commit/876cdab38656395f7871dd206180cdc0654b99fb))
* **ksw:** Apple-gated incremental ring indexing in the NEON global kernels ([#484](https://github.com/fg-labs/bwa-mem3/issues/484)) ([792cd9e](https://github.com/fg-labs/bwa-mem3/commit/792cd9ec25ef5e67585a9c1c965f47c27d391648))
* **mem:** look-ahead prefetch of the next read/pair's CIGAR-emission reference window ([#452](https://github.com/fg-labs/bwa-mem3/issues/452)) ([eb0c8c1](https://github.com/fg-labs/bwa-mem3/commit/eb0c8c17d28d2f4fe11178b152a49a279da99c11))
* **meth:** prune 3-letter over-seeding before SA resolution (~30% faster --meth) ([#441](https://github.com/fg-labs/bwa-mem3/issues/441)) ([f3048f0](https://github.com/fg-labs/bwa-mem3/commit/f3048f0b178f0cf0d63c4f6817fbae4dbcf60556))
* **ref:** SIMD 2-bit-&gt;byte reference unpack (fwd+rev, all arches) + prefetch short-ext/mate-rescue fetches ([#448](https://github.com/fg-labs/bwa-mem3/issues/448)) ([6955c8e](https://github.com/fg-labs/bwa-mem3/commit/6955c8e86dcae7f2ea9cd1e89abbe73ae539ad72))
* **rescue:** NEON mate-rescue kernel throughput (lazy query end, pad gather, 16-bit port, tiled SoA, epilogue trims, block checkpointing) ([#479](https://github.com/fg-labs/bwa-mem3/issues/479)) ([38ff9bb](https://github.com/fg-labs/bwa-mem3/commit/38ff9bbba4134b5a4c76779992db4d831177010c))
* **sam_encode:** finish the SSSE3 SEQ/QUAL encoders with one overlapped vector instead of a scalar tail ([#490](https://github.com/fg-labs/bwa-mem3/issues/490)) ([9ed9bc6](https://github.com/fg-labs/bwa-mem3/commit/9ed9bc65ebe2a0708b9794805469bf025c66d801))
* **sam_encode:** NEON SEQ/QUAL encoders finish with one overlapped vector; single-lookup reverse ([#481](https://github.com/fg-labs/bwa-mem3/issues/481)) ([823c9ba](https://github.com/fg-labs/bwa-mem3/commit/823c9ba06c039c2e7630f185d41cebf94f0510e3))
* **seeding:** enable the third-pass bwtseed lockstep on x86 when every thread has its own physical core ([#497](https://github.com/fg-labs/bwa-mem3/issues/497)) ([63eb8a4](https://github.com/fg-labs/bwa-mem3/commit/63eb8a4a6d6617cbcf7391e0a638c62d9c5e85f3))
* **sort:** pdqsort for the pairing and primary-marking sorts, hold-and-shift insertion pass in ks_introsort ([#499](https://github.com/fg-labs/bwa-mem3/issues/499)) ([3b72796](https://github.com/fg-labs/bwa-mem3/commit/3b727965c3b5f4b091d973ffa3507cacbc6bd4da))
* **x86:** build the AVX2 / AVX-512BW 16-bit batch wrappers' SoA with a tiled transpose ([#495](https://github.com/fg-labs/bwa-mem3/issues/495)) ([b4a4e61](https://github.com/fg-labs/bwa-mem3/commit/b4a4e61f95533d021763ed431ea9d1339fa3f086))
* **x86:** build the AVX2 / AVX-512BW 8-bit batch wrappers' SoA with a tiled transpose ([#492](https://github.com/fg-labs/bwa-mem3/issues/492)) ([a609cc7](https://github.com/fg-labs/bwa-mem3/commit/a609cc7e6a621715daab9f5d52efef8fec0addbf))
* **x86:** lower the AVX2 int16 wavefront crossover for global alignment to w &gt;= 10 ([#496](https://github.com/fg-labs/bwa-mem3/issues/496)) ([f51752b](https://github.com/fg-labs/bwa-mem3/commit/f51752b2b256e77c61922deb8924114517f6444b))
* **x86:** skip the AVX2 / AVX-512BW 8-bit extension kernels' wide per-row epilogue when no lane can change ([#494](https://github.com/fg-labs/bwa-mem3/issues/494)) ([a445084](https://github.com/fg-labs/bwa-mem3/commit/a445084f9356d46a1ebb1577ae6316424bc53ccc))


### Refactoring

* harden remaining aligner + vendored-klib memory-safety guards ([#505](https://github.com/fg-labs/bwa-mem3/issues/505)) ([50ac3bb](https://github.com/fg-labs/bwa-mem3/commit/50ac3bb0e45f95f2a86192d729f8a92f68ad1225))
* promote memory-safety asserts to xassert in the non-kernel sources ([#503](https://github.com/fg-labs/bwa-mem3/issues/503)) ([3abd774](https://github.com/fg-labs/bwa-mem3/commit/3abd774117d39059b4a786d37d992e9380c1e697))
* remove dead legacy BWT-index API, SMEM iterator, and AFF blocks ([#465](https://github.com/fg-labs/bwa-mem3/issues/465)) ([1dbb072](https://github.com/fg-labs/bwa-mem3/commit/1dbb072710cefefe9381be7fbb48885e62306952))
* **sw:** promote memory-safety asserts in the SW kernels to xassert ([#504](https://github.com/fg-labs/bwa-mem3/issues/504)) ([a909999](https://github.com/fg-labs/bwa-mem3/commit/a909999f860aae3bc22d80708f0df0aff230eb0c))


### Documentation

* correct source-doc comments; add fr_fastq CRLF-in-quality test case ([#450](https://github.com/fg-labs/bwa-mem3/issues/450)) ([8ab82b6](https://github.com/fg-labs/bwa-mem3/commit/8ab82b6c0d41448d4335f35acda308797ea279ae))
* **equivalence:** drop an out-of-scope external cross-reference from the gap-from-M note ([#442](https://github.com/fg-labs/bwa-mem3/issues/442)) ([1a4a8bd](https://github.com/fg-labs/bwa-mem3/commit/1a4a8bd878ed140874ddb52090f31f6be2b87d4e))
* neutralize internal tooling names in source comments ([#449](https://github.com/fg-labs/bwa-mem3/issues/449)) ([426ea8d](https://github.com/fg-labs/bwa-mem3/commit/426ea8dcc8a962a75dcd6c473d784889c387e5ed))
* **readme:** update performance tables for v0.11.0 ([#443](https://github.com/fg-labs/bwa-mem3/issues/443)) ([bd42358](https://github.com/fg-labs/bwa-mem3/commit/bd423584fa114873d6bfa95d3812c19c4a0df649))

## [0.11.0](https://github.com/fg-labs/bwa-mem3/compare/v0.10.0...v0.11.0) (2026-09-01)


### Features

* **bsw:** byte-identical extension-DP job dedup with a self-calibrating on/off controller ([#415](https://github.com/fg-labs/bwa-mem3/issues/415)) ([5bfa754](https://github.com/fg-labs/bwa-mem3/commit/5bfa754afef722ee605937fad9e673496e036d5b))
* **mem:** --dedup-reads whole-read-pair memoization (panel speed lever, byte-identical) ([#433](https://github.com/fg-labs/bwa-mem3/issues/433)) ([a6bf411](https://github.com/fg-labs/bwa-mem3/commit/a6bf411798a44a98d35a444b5040287f8b7870e7))
* **mem:** add --no-adaptive-band to opt out of adaptive banded-SW under --fast ([#417](https://github.com/fg-labs/bwa-mem3/issues/417)) ([ca4f336](https://github.com/fg-labs/bwa-mem3/commit/ca4f3361a6d5c1aa3e9953e63417cbaccf6485b9))


### Bug Fixes

* **bsw:** zero padded idr/idq in the AVX2 8-bit banded-SW wrapper ([#434](https://github.com/fg-labs/bwa-mem3/issues/434)) ([7b7a7eb](https://github.com/fg-labs/bwa-mem3/commit/7b7a7eb4d9de9b421ab25d5781adbf4a6608fa31))
* **bsw:** zero padded len2 in the AVX-512 8-bit banded-SW wrapper ([#439](https://github.com/fg-labs/bwa-mem3/issues/439)) ([ab9159b](https://github.com/fg-labs/bwa-mem3/commit/ab9159bd28ccc870f6bf5d70760e26756834cfc3))
* **bsw:** zero padded-lane h0 in the banded-SW wrapper padding loops ([#435](https://github.com/fg-labs/bwa-mem3/issues/435)) ([082cd90](https://github.com/fg-labs/bwa-mem3/commit/082cd9035fb905ac6cc1fe8a18a063ecfeac602f))
* clamp pwrite_all requests to 1GiB so &gt;2GiB index writes work on macOS ([#419](https://github.com/fg-labs/bwa-mem3/issues/419)) ([7bd35c3](https://github.com/fg-labs/bwa-mem3/commit/7bd35c3fdaf22af298d5870664a07b6b822d4712))
* **extend:** cap the 8-bit banded-SW envelope at w=124 (int8 offset wrap) ([#422](https://github.com/fg-labs/bwa-mem3/issues/422)) ([6def77e](https://github.com/fg-labs/bwa-mem3/commit/6def77e631d4770772f7dfef074041c5184bfa78))
* **extend:** compute the 16-bit banded-SW band clamp in wide arithmetic ([#423](https://github.com/fg-labs/bwa-mem3/issues/423)) ([5ffab89](https://github.com/fg-labs/bwa-mem3/commit/5ffab8939aeed31ed38050612598fab4d51dff9c))
* **extend:** gate the vector banded-SW z-drop on zdrop &gt; 0 ([#424](https://github.com/fg-labs/bwa-mem3/issues/424)) ([90c3e55](https://github.com/fg-labs/bwa-mem3/commit/90c3e5554a750763a8e00dba11a0b7e81ee48b7e))
* **ksw:** free the int16 wavefront scratch on worker-thread exit (LSan) ([#431](https://github.com/fg-labs/bwa-mem3/issues/431)) ([b44cdf3](https://github.com/fg-labs/bwa-mem3/commit/b44cdf3cbffbfb2e66413577cc62318f75ea6a51))
* **kswv:** zero padded-lane idr/idq/h0 in the mate-rescue wrapper padding loops ([#436](https://github.com/fg-labs/bwa-mem3/issues/436)) ([81afa59](https://github.com/fg-labs/bwa-mem3/commit/81afa59c1557ba4eb7319687b8e5465bef8cdd42))
* **rescue:** correct and tighten the u8 mate-rescue admission bound ([#421](https://github.com/fg-labs/bwa-mem3/issues/421)) ([12cb1a5](https://github.com/fg-labs/bwa-mem3/commit/12cb1a5ede80334d2447d437e34610056a95748e))


### Performance

* **bsw:** prefetch next batch's ref/query in the NEON 8-bit wrapper ([#190](https://github.com/fg-labs/bwa-mem3/issues/190)) ([7131a2b](https://github.com/fg-labs/bwa-mem3/commit/7131a2b730829ce794e8f51e34a96fcfb00d0992))
* **bsw:** use SYM 16-bit prepass on NEON, keep byte-LUT on x86 ([#411](https://github.com/fg-labs/bwa-mem3/issues/411)) ([ada4885](https://github.com/fg-labs/bwa-mem3/commit/ada488548bfbcaa2883e5d6fbbea2e0508ea15e5))
* **chain:** reuse the per-read chaining B-tree instead of re-allocating it ([#416](https://github.com/fg-labs/bwa-mem3/issues/416)) ([4b01ff2](https://github.com/fg-labs/bwa-mem3/commit/4b01ff2fa79fdff171c17b5ccf16554bb6b19492))
* **extend:** extend the certified probe rung to the 16-bit tier ([#429](https://github.com/fg-labs/bwa-mem3/issues/429)) ([c5e8ef8](https://github.com/fg-labs/bwa-mem3/commit/c5e8ef82cdeb7710c6c0bdde08f4588a3793108a))
* **extend:** raise ungapped-scan cap to 512 for long-read fast-path (byte-identical) ([#426](https://github.com/fg-labs/bwa-mem3/issues/426)) ([ba7a497](https://github.com/fg-labs/bwa-mem3/commit/ba7a497ee6999d35a1c6653a6af8878ec511b9b2))
* **extend:** route proven-narrow 8-bit extensions through a certified probe rung ([#427](https://github.com/fg-labs/bwa-mem3/issues/427)) ([9461c0d](https://github.com/fg-labs/bwa-mem3/commit/9461c0ddd46fd4aff19896952b0bc615448230de))
* **extend:** widen the certified adaptive-band probe past the fixed 20-cell start ([#428](https://github.com/fg-labs/bwa-mem3/issues/428)) ([672d69b](https://github.com/fg-labs/bwa-mem3/commit/672d69bee57d9527bfc085e6502018e2f66785d3))
* **ksw:** vectorize ksw_global2 with a byte-identical anti-diagonal SIMD kernel ([#418](https://github.com/fg-labs/bwa-mem3/issues/418)) ([d815814](https://github.com/fg-labs/bwa-mem3/commit/d815814233e570db2672c30a0fa873fa9444ad30))
* **mem:** prefetch the CIGAR-emission reference-window cache line ([#425](https://github.com/fg-labs/bwa-mem3/issues/425)) ([cad4b4c](https://github.com/fg-labs/bwa-mem3/commit/cad4b4c7d2d3d35c4c728bb8c4f2ce5192f57d86))
* **seed:** K-only backward extension in the SMEM pass, with micro-specializations ([#432](https://github.com/fg-labs/bwa-mem3/issues/432)) ([ef6c324](https://github.com/fg-labs/bwa-mem3/commit/ef6c32425410c955bd7cfe8b09907bda37f38bc5))
* **seed:** make the phase-2 SMEM lockstep probe opt-in, not default ([#414](https://github.com/fg-labs/bwa-mem3/issues/414)) ([397e1a6](https://github.com/fg-labs/bwa-mem3/commit/397e1a6851dcadcc41d5fa125ea7b7704a160945))
* sound byte-identical adaptive extension band (default on) ([#420](https://github.com/fg-labs/bwa-mem3/issues/420)) ([7733cf5](https://github.com/fg-labs/bwa-mem3/commit/7733cf569d5e3a9be053022091f6b36f334cd152))


### Documentation

* **mem:** document infer_bw as the ungapped-CIGAR fast path; drop stale FIXME ([#430](https://github.com/fg-labs/bwa-mem3/issues/430)) ([fb43e19](https://github.com/fg-labs/bwa-mem3/commit/fb43e19aa2ed855b4fb023e3d107f6247915f9e3))
* **readme:** add performance section with current-release + full history ([#410](https://github.com/fg-labs/bwa-mem3/issues/410)) ([d1e9b43](https://github.com/fg-labs/bwa-mem3/commit/d1e9b43bc6d80bf017034e4667540cf3ba1ba479))

## [0.10.0](https://github.com/fg-labs/bwa-mem3/compare/v0.9.0...v0.10.0) (2026-08-21)


### Features

* **cli:** add --hic as an alias for -5SP ([#372](https://github.com/fg-labs/bwa-mem3/issues/372)) ([d00d97d](https://github.com/fg-labs/bwa-mem3/commit/d00d97dbeec4646862f97ebcfb125e678a40ea5f)), closes [#368](https://github.com/fg-labs/bwa-mem3/issues/368)
* **mem:** --huge-pages to back the index with 1 GB pages when available ([#405](https://github.com/fg-labs/bwa-mem3/issues/405)) ([371a181](https://github.com/fg-labs/bwa-mem3/commit/371a1819802c2962b768c3b165f0d1319a6a75b3))


### Bug Fixes

* **chain:** clamp mem_chain_weight to the width of mem_chain_t::w ([#376](https://github.com/fg-labs/bwa-mem3/issues/376)) ([ad3045f](https://github.com/fg-labs/bwa-mem3/commit/ad3045fe9b371dd8523451ccf9a5083e471aac13)), closes [#309](https://github.com/fg-labs/bwa-mem3/issues/309)
* **compat:** model the all-chains-dropped divergence per --compat target ([#374](https://github.com/fg-labs/bwa-mem3/issues/374)) ([a73ada0](https://github.com/fg-labs/bwa-mem3/commit/a73ada0318ff2f19146183ad4fedd0a96b0ab384)), closes [#310](https://github.com/fg-labs/bwa-mem3/issues/310)
* **kvec:** abort on realloc failure instead of leaking + NULL-deref ([#398](https://github.com/fg-labs/bwa-mem3/issues/398)) ([d199db1](https://github.com/fg-labs/bwa-mem3/commit/d199db15b0e1e15e15dcab67e7e69fb2ba13be3f))
* **reader:** prevent a paired-end out-of-bounds write in bseq_read_fast ([#395](https://github.com/fg-labs/bwa-mem3/issues/395)) ([6fb093c](https://github.com/fg-labs/bwa-mem3/commit/6fb093c98824ce95483dc292a1bebd6e74101d0f))


### Performance

* **bandedSWA:** unmasked fast-regime for the fully-in-band extension columns ([#408](https://github.com/fg-labs/bwa-mem3/issues/408)) ([70c3baa](https://github.com/fg-labs/bwa-mem3/commit/70c3baa78b19f79a17c33c2e73ff160a7f7ed7da))
* **bsw,kswv:** drop sse2neon translation overhead in the NEON banded-SW kernels ([#378](https://github.com/fg-labs/bwa-mem3/issues/378)) ([aecc30d](https://github.com/fg-labs/bwa-mem3/commit/aecc30d166a63e711d710f6b24186a74f9e35501))
* **bsw:** drop a redundant per-cell argmax compare the AVX2 twin already dropped ([#379](https://github.com/fg-labs/bwa-mem3/issues/379)) ([0c68c84](https://github.com/fg-labs/bwa-mem3/commit/0c68c84ac8b038a816a4252c1378e05f49ac0cb5))
* **bsw:** skip sse2neon's index-mask in the NEON score-LUT gathers ([#381](https://github.com/fg-labs/bwa-mem3/issues/381)) ([9f7514c](https://github.com/fg-labs/bwa-mem3/commit/9f7514c4dced93db91b3f68165be674b61200a36))
* **classa:** stacked byte-identical local-opts (F3,L3,L7,L8,L17,L27) ([#387](https://github.com/fg-labs/bwa-mem3/issues/387)) ([f8bc444](https://github.com/fg-labs/bwa-mem3/commit/f8bc444d52169b125a9f65fd61b3378e8fe63e5a))
* **dedup:** sort a (key,index) permutation, dropping the per-call save-copy ([#399](https://github.com/fg-labs/bwa-mem3/issues/399)) ([937c2fa](https://github.com/fg-labs/bwa-mem3/commit/937c2fac9a5996fb1a48f7cf54353527c4353957))
* **kswv:** use andnot for the AVX2 16-bit rescue boundary-zero ([#401](https://github.com/fg-labs/bwa-mem3/issues/401)) ([b798992](https://github.com/fg-labs/bwa-mem3/commit/b7989929e1b8ab28e8601a1fa354aeb951042ba7))
* **rescue:** fuse the u8 mate-rescue diagonal with USQADD ([#406](https://github.com/fg-labs/bwa-mem3/issues/406)) ([1d2e20f](https://github.com/fg-labs/bwa-mem3/commit/1d2e20fb8eb6618c8921f9bcfa6dd02ee5c5311c))
* **rescue:** process the u8 mate-rescue kernel two target rows per pass ([#407](https://github.com/fg-labs/bwa-mem3/issues/407)) ([0020016](https://github.com/fg-labs/bwa-mem3/commit/0020016cf8ebe06605b6b576e9e00fe6703def05))
* **seed:** auto-tune the phase-2 SMEM lockstep width at startup ([#393](https://github.com/fg-labs/bwa-mem3/issues/393)) ([6a7f146](https://github.com/fg-labs/bwa-mem3/commit/6a7f1466864a49e84f9638f72851e507eddd81a3))


### Refactoring

* **simd:** make simd_compat.h explicitly ARM-only; drop dead x86 branches ([#394](https://github.com/fg-labs/bwa-mem3/issues/394)) ([8cc29e3](https://github.com/fg-labs/bwa-mem3/commit/8cc29e3b73125679e9d4bc19c2c1870e6b203795))


### Documentation

* **bwamem:** document that the no-extension seedcov recompute is load-bearing ([#386](https://github.com/fg-labs/bwa-mem3/issues/386)) ([c0526e5](https://github.com/fg-labs/bwa-mem3/commit/c0526e55c86b46dda8fc231ec9cab9208f356111))
* document 1 GB huge pages for the index as a Linux deployment lever ([#404](https://github.com/fg-labs/bwa-mem3/issues/404)) ([017925a](https://github.com/fg-labs/bwa-mem3/commit/017925a2381a1b4eede5f9400a963b127c32a7d8)), closes [#377](https://github.com/fg-labs/bwa-mem3/issues/377)
* document plain, --compat, and --fast alignment modes ([#392](https://github.com/fg-labs/bwa-mem3/issues/392)) ([a6c3c86](https://github.com/fg-labs/bwa-mem3/commit/a6c3c861ed1cdb3d950ca04e58d8b210880fe52a))
* note that -I leaves non-FR orientations without a distribution ([#370](https://github.com/fg-labs/bwa-mem3/issues/370)) ([236b270](https://github.com/fg-labs/bwa-mem3/commit/236b27099c8f7596a12aaae3de8e11a6797a8f33)), closes [#369](https://github.com/fg-labs/bwa-mem3/issues/369)
* retire drifted PR catalog for a verified upstream-disposition record ([#400](https://github.com/fg-labs/bwa-mem3/issues/400)) ([593ca59](https://github.com/fg-labs/bwa-mem3/commit/593ca5959ed9a679666dd7dd34db8c7a2665e606))

## [0.9.0](https://github.com/fg-labs/bwa-mem3/compare/v0.8.0...v0.9.0) (2026-08-06)


### Features

* **mem:** make --compat=bwa-mem selectable ([#360](https://github.com/fg-labs/bwa-mem3/issues/360)) ([22d604d](https://github.com/fg-labs/bwa-mem3/commit/22d604d98a9d55d982dbb5e121bb96c9ef3f61b6))


### Bug Fixes

* **bam:** propagate bam_aux_append failures instead of dropping tags ([#367](https://github.com/fg-labs/bwa-mem3/issues/367)) ([9e7c600](https://github.com/fg-labs/bwa-mem3/commit/9e7c6001b866ec3f044c8f54a5f63d0c6af28c60))
* **bam:** render pa:f from the same definition as the SAM writer ([#366](https://github.com/fg-labs/bwa-mem3/issues/366)) ([fd7e3fe](https://github.com/fg-labs/bwa-mem3/commit/fd7e3fe04a5345d68bd60d73095602f3493c8848)), closes [#365](https://github.com/fg-labs/bwa-mem3/issues/365)
* **pair:** derive FLAG 0x2 from a[0] by default, matching both upstreams ([#363](https://github.com/fg-labs/bwa-mem3/issues/363)) ([a9a96cc](https://github.com/fg-labs/bwa-mem3/commit/a9a96ccfaf4cd7e6f74aa6a510c4ecf97ab3013e))


### Documentation

* **changelog:** backtick SAM header tags to stop @-mentioning users ([#359](https://github.com/fg-labs/bwa-mem3/issues/359)) ([769baec](https://github.com/fg-labs/bwa-mem3/commit/769baeccd5341eb2b30f3f83be5c22b4186bf023))
* **readme:** state bwa-mem2 parity and surface --compat ([#364](https://github.com/fg-labs/bwa-mem3/issues/364)) ([668b21e](https://github.com/fg-labs/bwa-mem3/commit/668b21ecfa2645f9a37eba63dd6a9f7e093794dd))

## [0.8.0](https://github.com/fg-labs/bwa-mem3/compare/v0.7.0...v0.8.0) (2026-08-03)


### ⚠ BREAKING CHANGES

* **meth:** `bwa-mem3 mem --meth` now writes SAM text instead of BAM. Add `--bam` to any script that depended on the old behavior. Pipelines that pipe into samtools need no change — samtools autodetects SAM text.

### Features

* **bam:** warn that in-process compressed BAM is single-threaded ([#287](https://github.com/fg-labs/bwa-mem3/issues/287)) ([9cd414d](https://github.com/fg-labs/bwa-mem3/commit/9cd414dcfd4f98b75f1fb71f570a769143455923))
* **mem:** --compat target enum with record + header byte-identity to bwa-mem2 ([#277](https://github.com/fg-labs/bwa-mem3/issues/277)) ([265b427](https://github.com/fg-labs/bwa-mem3/commit/265b42769731b09d8cca1221148c5f2be98faeb6))
* **mem:** band mate rescue to a k-mer anchor diagonal (--rescue-kmer) ([#335](https://github.com/fg-labs/bwa-mem3/issues/335)) ([6ce2b70](https://github.com/fg-labs/bwa-mem3/commit/6ce2b70509446c874fb7f6bd037bd6553e0a1e23))
* **meth:** add --meth-tags to select which Bismark tags are emitted ([#333](https://github.com/fg-labs/bwa-mem3/issues/333)) ([3ec4500](https://github.com/fg-labs/bwa-mem3/commit/3ec4500fc3e26c9e3140db1c0d4aa81fd84d1f8d)), closes [#331](https://github.com/fg-labs/bwa-mem3/issues/331)
* **meth:** let --bam choose the output container under --meth ([#341](https://github.com/fg-labs/bwa-mem3/issues/341)) ([ed4400c](https://github.com/fg-labs/bwa-mem3/commit/ed4400c5f09302160366403789eddbcf7d41a5f5))


### Bug Fixes

* **bntseq:** don't poison the pac-fetch buffer in release builds ([#263](https://github.com/fg-labs/bwa-mem3/issues/263)) ([1252f1b](https://github.com/fg-labs/bwa-mem3/commit/1252f1bf4245fa4f2245c64157109e6cc17bd88e))
* **bsw:** compute the 8-bit band clamp in wide arithmetic ([#270](https://github.com/fg-labs/bwa-mem3/issues/270)) ([00ade6d](https://github.com/fg-labs/bwa-mem3/commit/00ade6d9930bf4d5bf0609dd3480b58b4fee7509))
* **bsw:** correct 8-bit banded-SW z-drop and seed clamp at high seed scores (all tiers) ([#273](https://github.com/fg-labs/bwa-mem3/issues/273)) ([e722ed0](https://github.com/fg-labs/bwa-mem3/commit/e722ed06dd71d0186c401ce2f0e163d32b0a7ad7))
* **build:** generate header dependencies instead of a hand-maintained list ([#299](https://github.com/fg-labs/bwa-mem3/issues/299)) ([414ac7e](https://github.com/fg-labs/bwa-mem3/commit/414ac7e614db17a3564ae5f9cfdab4f5e6d54ad4))
* **chain:** keep sizeof(mem_chain_t) at 48 B to preserve bwa-mem2 chaining parity ([#268](https://github.com/fg-labs/bwa-mem3/issues/268)) ([a9d9445](https://github.com/fg-labs/bwa-mem3/commit/a9d9445cb984115887184e5bdb0a5ddc41e74708))
* check debug_macro_flag_lint's directory argument before cd ([#352](https://github.com/fg-labs/bwa-mem3/issues/352)) ([14d8096](https://github.com/fg-labs/bwa-mem3/commit/14d8096fec6e657e6008044267354f57c42c3fea))
* **coderabbit:** list main in auto_review.base_branches ([#358](https://github.com/fg-labs/bwa-mem3/issues/358)) ([63add93](https://github.com/fg-labs/bwa-mem3/commit/63add93a2a2cc2f02f216ff4ddbf1cb07ede634d))
* **header:** emit one default `@HD` on every output path ([#291](https://github.com/fg-labs/bwa-mem3/issues/291)) ([56889e1](https://github.com/fg-labs/bwa-mem3/commit/56889e1f5733b72f333fa12faf0ea82157f92d3f)), closes [#288](https://github.com/fg-labs/bwa-mem3/issues/288)
* **index:** cap each pread() at 1GiB so large indexes load on macOS ([#259](https://github.com/fg-labs/bwa-mem3/issues/259)) ([1db6697](https://github.com/fg-labs/bwa-mem3/commit/1db6697cb5456a5905c1e7ce736f4f4d63431334))
* **index:** resolve the auto memory budget from the host, not a 32 GiB cap ([#300](https://github.com/fg-labs/bwa-mem3/issues/300)) ([a8ac368](https://github.com/fg-labs/bwa-mem3/commit/a8ac3683c521bd7f388bb201f75b9a23af1280d4))
* **kswv:** zero query padding in the NEON and AVX-512BW 8-bit mate-rescue kernels ([#290](https://github.com/fg-labs/bwa-mem3/issues/290)) ([b8d5aa3](https://github.com/fg-labs/bwa-mem3/commit/b8d5aa38856d7149bcdf9161a1d5ca38ec5a5bdc))
* **mem:** guard allocations with xassert so OOM checks survive NDEBUG ([#312](https://github.com/fg-labs/bwa-mem3/issues/312)) ([8898782](https://github.com/fg-labs/bwa-mem3/commit/88987823179e8aa179a53d15b8743fa17f22b947))
* **mem:** make the batch-size cap opt-in so default batching matches bwa-mem2 ([#298](https://github.com/fg-labs/bwa-mem3/issues/298)) ([5a85305](https://github.com/fg-labs/bwa-mem3/commit/5a85305fee874ba16aa3e47d10eedbf4e7ea248e))
* **meth:** derive NM/MD from the scoring matrix so conversions are not counted ([#332](https://github.com/fg-labs/bwa-mem3/issues/332)) ([6aa4675](https://github.com/fg-labs/bwa-mem3/commit/6aa4675636673d94fdbbe768671e4ff56e4cad07)), closes [#327](https://github.com/fg-labs/bwa-mem3/issues/327)
* **meth:** diagnose orphaned --meth/--meth-tags values instead of aligning to them ([#334](https://github.com/fg-labs/bwa-mem3/issues/334)) ([a18b19b](https://github.com/fg-labs/bwa-mem3/commit/a18b19bf48a45d1bfb303645b04e73f458365743)), closes [#331](https://github.com/fg-labs/bwa-mem3/issues/331)
* **meth:** emit MQ:i and HN:i from the --meth BAM writer ([#304](https://github.com/fg-labs/bwa-mem3/issues/304)) ([70d1270](https://github.com/fg-labs/bwa-mem3/commit/70d1270666b3d50d5a51c94b795a7570cd28531a)), closes [#296](https://github.com/fg-labs/bwa-mem3/issues/296)
* **meth:** reject mate rescues whose SW alignment runs past the read ([#258](https://github.com/fg-labs/bwa-mem3/issues/258)) ([6ecc61b](https://github.com/fg-labs/bwa-mem3/commit/6ecc61b30a3a38c225cd7641de4ae7ed372e25fa))
* **sam:** make the SAM-A9 rid check opt-in so the recompute is skipped ([#330](https://github.com/fg-labs/bwa-mem3/issues/330)) ([87f3bd6](https://github.com/fg-labs/bwa-mem3/commit/87f3bd6b56eac5b01b97e496fd5730106f52a6b0))
* **simd:** map _MM_HINT_T0 to L1, not L3, on arm64 ([#262](https://github.com/fg-labs/bwa-mem3/issues/262)) ([34cb389](https://github.com/fg-labs/bwa-mem3/commit/34cb3891d5afd773279900b8428d0b5bf956a921))


### Performance

* **bntseq:** O(1) contig bucket table for bns_pos2rid ([#275](https://github.com/fg-labs/bwa-mem3/issues/275)) ([e0291ec](https://github.com/fg-labs/bwa-mem3/commit/e0291ec3a352e79b3dcd16a254f4ea6ce451313c))
* **bntseq:** unpack the 2-bit reference with a byte-&gt;4-base LUT ([#274](https://github.com/fg-labs/bwa-mem3/issues/274)) ([a9b570f](https://github.com/fg-labs/bwa-mem3/commit/a9b570fb302b5b365612164b85ddad6339b1b28c))
* **bsw:** admit high-h0 pairs to the 8-bit banded-SW tier ([#321](https://github.com/fg-labs/bwa-mem3/issues/321)) ([35f3238](https://github.com/fg-labs/bwa-mem3/commit/35f3238c1f4d52d2b0e94fc037db68a22d6314f6))
* **bsw:** drop a redundant compare in the 8-bit row argmax ([#266](https://github.com/fg-labs/bwa-mem3/issues/266)) ([ed34d5d](https://github.com/fg-labs/bwa-mem3/commit/ed34d5d9787313aab2ed012dcce1a8ec04870f76))
* **bsw:** fuse the SBT pre-pass into the 8-bit DP loop with two LUTs ([#280](https://github.com/fg-labs/bwa-mem3/issues/280)) ([94cbdf2](https://github.com/fg-labs/bwa-mem3/commit/94cbdf271a08c70ebf20abe645b412df33bc8ff5))
* **bsw:** pack the int8 lane groups by max(len1,len2) ([#283](https://github.com/fg-labs/bwa-mem3/issues/283)) ([7898254](https://github.com/fg-labs/bwa-mem3/commit/78982548c6b306daaea945a9333a70390ea34fb2))
* **chain:** hoist chain bounds and memoize the per-chain log() ([#265](https://github.com/fg-labs/bwa-mem3/issues/265)) ([7703634](https://github.com/fg-labs/bwa-mem3/commit/7703634884c5cc7c70f1479b121c2782ce527932))
* **chain:** skip side-effect-free comparisons in mem_chain_flt ([#326](https://github.com/fg-labs/bwa-mem3/issues/326)) ([6ca3c7e](https://github.com/fg-labs/bwa-mem3/commit/6ca3c7ef6bea30f09f927867bcf145c8cd20b9de))
* **io:** pool per-read string fields in a per-chunk arena ([#293](https://github.com/fg-labs/bwa-mem3/issues/293)) ([c63eba0](https://github.com/fg-labs/bwa-mem3/commit/c63eba080791c864e95000aa979b9733cfb7ec02))
* **kswv:** recover the query end after the row, via block checkpoints ([#328](https://github.com/fg-labs/bwa-mem3/issues/328)) ([f099e79](https://github.com/fg-labs/bwa-mem3/commit/f099e79d1c4e0cf2f06b00fe23ee60f013f20ba2))
* **kswv:** stop testing for query padding on columns that cannot have any ([#324](https://github.com/fg-labs/bwa-mem3/issues/324)) ([90be8df](https://github.com/fg-labs/bwa-mem3/commit/90be8df08bb2823b95dfa27897da92c08c17e7d9))
* **main:** calibrate proc_freq without sleeping a full second ([#295](https://github.com/fg-labs/bwa-mem3/issues/295)) ([052a84a](https://github.com/fg-labs/bwa-mem3/commit/052a84a20f229a915592f975181de9eaf4bf7ff2))
* **mem:** fuse the seed and extend kt_for passes ([#264](https://github.com/fg-labs/bwa-mem3/issues/264)) ([d4127e9](https://github.com/fg-labs/bwa-mem3/commit/d4127e9cb7a02b8b033402d622954d183c71d656))
* **mem:** read a pestat cohort in slices so compute starts sooner ([#305](https://github.com/fg-labs/bwa-mem3/issues/305)) ([212ed34](https://github.com/fg-labs/bwa-mem3/commit/212ed34d3a0254db78e7a7db3c029582f53e65d7))
* **mem:** reserve the cohort accumulator from task_size instead of doubling ([#342](https://github.com/fg-labs/bwa-mem3/issues/342)) ([80e40ad](https://github.com/fg-labs/bwa-mem3/commit/80e40ad351c41a1a23e4c7a8278cdee809e57b56))
* **mem:** size chaining scratch per thread instead of per read ([#297](https://github.com/fg-labs/bwa-mem3/issues/297)) ([3d66be4](https://github.com/fg-labs/bwa-mem3/commit/3d66be4da53acea114cf45de25c347c798e70f6a))
* **mem:** size the cohort ramp so it cannot outrun the reader ([#315](https://github.com/fg-labs/bwa-mem3/issues/315)) ([160adae](https://github.com/fg-labs/bwa-mem3/commit/160adae9b418adcf320247a016bb9caea3a186f0))
* **mem:** size the per-chunk read pool from the actual read count ([#279](https://github.com/fg-labs/bwa-mem3/issues/279)) ([3848339](https://github.com/fg-labs/bwa-mem3/commit/3848339b55706bcece1fc18ccbc884ed27651448))
* **meth:** share the generic writer's per-record scratch with the meth writer ([#306](https://github.com/fg-labs/bwa-mem3/issues/306)) ([8fade15](https://github.com/fg-labs/bwa-mem3/commit/8fade150e18195fd863d7bdda9b07a07684b5607))
* **rescue:** drop redundant mate-query copies in batched mate-SW ([#284](https://github.com/fg-labs/bwa-mem3/issues/284)) ([32f17e5](https://github.com/fg-labs/bwa-mem3/commit/32f17e5809fa744a0d74d20d24365d45b893d8bb))
* **rescue:** single-position anchor index, plus an opt-in --rescue-skip gate ([#349](https://github.com/fg-labs/bwa-mem3/issues/349)) ([e7e00af](https://github.com/fg-labs/bwa-mem3/commit/e7e00af4471a6f400a34346cf868016223f5e8a8))
* **sam,seed:** micro-cleanups in SAM formatting and seeding ([#286](https://github.com/fg-labs/bwa-mem3/issues/286)) ([82257ab](https://github.com/fg-labs/bwa-mem3/commit/82257abcf33a6056c49490e444165d48ee803973))
* **seed:** correct the FM-index checkpoint prefetch targets ([#267](https://github.com/fg-labs/bwa-mem3/issues/267)) ([6455cad](https://github.com/fg-labs/bwa-mem3/commit/6455cadea07e60859740b3174ebb79fbfd397ed2))
* **seed:** reuse sortSMEMs counting-sort scratch across batches ([#278](https://github.com/fg-labs/bwa-mem3/issues/278)) ([394f8f8](https://github.com/fg-labs/bwa-mem3/commit/394f8f8110f7d15be7ef2ca38c335590aa1e0284))
* **sort:** move the pdqsort/total-order dedup sort behind --fast ([#257](https://github.com/fg-labs/bwa-mem3/issues/257)) ([34b3446](https://github.com/fg-labs/bwa-mem3/commit/34b34466bce9412842d7eed1da3c772d38bad87d))
* **sort:** run pdqsort in the dedup sorts when the comparator sees no tie ([#261](https://github.com/fg-labs/bwa-mem3/issues/261)) ([7481c4f](https://github.com/fg-labs/bwa-mem3/commit/7481c4ffa7ac9a1a55b249fd0f7269b5e4c38f9b))


### Refactoring

* **bsw:** derive extension gaps from M again (bwa-mem2 compatibility) ([#256](https://github.com/fg-labs/bwa-mem3/issues/256)) ([771376e](https://github.com/fg-labs/bwa-mem3/commit/771376e3839275910704972d9a1a1915766b1eec))
* **bsw:** drop the unreachable 8-bit re-baselining in the AVX2/AVX-512 kernels ([#272](https://github.com/fg-labs/bwa-mem3/issues/272)) ([f1a0da6](https://github.com/fg-labs/bwa-mem3/commit/f1a0da65bab8f1cdca2192b9e56671767df0cabd))
* **bsw:** drop the unreachable 8-bit score re-baselining ([#271](https://github.com/fg-labs/bwa-mem3/issues/271)) ([ecebf2b](https://github.com/fg-labs/bwa-mem3/commit/ecebf2b34fb26bdddd212007bf58b25cf893032e))
* **chain:** fuse mem_chain_weight's two seed sweeps into one ([#322](https://github.com/fg-labs/bwa-mem3/issues/322)) ([500c9cb](https://github.com/fg-labs/bwa-mem3/commit/500c9cbcb3a62c023673c58fdc5cc985619dc4f8))
* **chain:** remove dead work from the chaining path ([#285](https://github.com/fg-labs/bwa-mem3/issues/285)) ([8de7e5b](https://github.com/fg-labs/bwa-mem3/commit/8de7e5bb91229b7b6efb9684d82f0cb6d22f4c4f))
* **chain:** tidy mem_chain_flt's filter loops ([#323](https://github.com/fg-labs/bwa-mem3/issues/323)) ([095b401](https://github.com/fg-labs/bwa-mem3/commit/095b401be04aa65348b5f65da7438f0347e3edc1))
* **header:** one generated-`@SQ` builder, one scanner, one record iterator ([#292](https://github.com/fg-labs/bwa-mem3/issues/292)) ([37e5e4a](https://github.com/fg-labs/bwa-mem3/commit/37e5e4a6a18c66ed3e4be5e818a4b57f5dafff86))
* **meth:** name the native-regen decision and document the hypothesis invariant ([#337](https://github.com/fg-labs/bwa-mem3/issues/337)) ([97eb3be](https://github.com/fg-labs/bwa-mem3/commit/97eb3be3a92c3f5963b41e1ad0cfef6a5aeaa55c))


### Documentation

* correct the developer guide's account of the source-only lints ([#354](https://github.com/fg-labs/bwa-mem3/issues/354)) ([a8825f5](https://github.com/fg-labs/bwa-mem3/commit/a8825f52a59a8abe4eed9673c1c3e77a33c046ff))
* **equivalence:** reflect restored bwa-mem2 byte-identity on the drop-in profile ([#276](https://github.com/fg-labs/bwa-mem3/issues/276)) ([8dbf218](https://github.com/fg-labs/bwa-mem3/commit/8dbf218adeeb1215e04619d921bbec18e0746d6f))
* **kswv:** the phase-1 boundary-mask cost is measured now, not unmeasurable ([#308](https://github.com/fg-labs/bwa-mem3/issues/308)) ([136cc9f](https://github.com/fg-labs/bwa-mem3/commit/136cc9ffac6ce857933b9bd7850549402e63de47))
* **memory:** measure the -t batch multiplier cost and correct the resident index figure ([#319](https://github.com/fg-labs/bwa-mem3/issues/319)) ([804f20b](https://github.com/fg-labs/bwa-mem3/commit/804f20bd41b806af4873325583681a0bc1bad1dc))
* **test:** describe the source-only lints' input contract ([#339](https://github.com/fg-labs/bwa-mem3/issues/339)) ([de77830](https://github.com/fg-labs/bwa-mem3/commit/de77830153e019b829d8f33ccd609e55703e149e))
* **test:** replace the dead phiX example for running a regression test ([#345](https://github.com/fg-labs/bwa-mem3/issues/345)) ([d3d9a53](https://github.com/fg-labs/bwa-mem3/commit/d3d9a5322123fc45320e017ae52650af19a94cf2))

## [0.7.0](https://github.com/fg-labs/bwa-mem3/compare/v0.6.0...v0.7.0) (2026-07-23)


### Features

* **bsw:** add BWAMEM3_DUMP_PAIRS to observe extension pairs ([#239](https://github.com/fg-labs/bwa-mem3/issues/239)) ([c4d7480](https://github.com/fg-labs/bwa-mem3/commit/c4d748084e4d844e1448f3c7f7b0c5039f9d8406))
* **meth:** add --meth=taps for TAPS methylation chemistry ([#228](https://github.com/fg-labs/bwa-mem3/issues/228)) ([0b8163d](https://github.com/fg-labs/bwa-mem3/commit/0b8163d2632bd168d2848617858176ac9ce5c127))
* **meth:** drop cross-chemistry seeds by read number ([#225](https://github.com/fg-labs/bwa-mem3/issues/225)) ([6e21a37](https://github.com/fg-labs/bwa-mem3/commit/6e21a37e40e0013916863673622b01fd694dbf58))
* **meth:** NEUTRAL --meth-scoring (TAPS default) + batched kswv rescue ([#243](https://github.com/fg-labs/bwa-mem3/issues/243)) ([f36dc5a](https://github.com/fg-labs/bwa-mem3/commit/f36dc5a05e820985ed3f9f802f5a88840c3ea978))


### Bug Fixes

* **ext:** tighten ungapped fast-path mismatch bound to the strict form ([#231](https://github.com/fg-labs/bwa-mem3/issues/231)) ([5c53540](https://github.com/fg-labs/bwa-mem3/commit/5c5354042b2036882fa8840b3ad62a78f7eed853))
* **fast:** enable --extend-mate-concordant and raise chain cap to 20 for non-meth --fast ([#218](https://github.com/fg-labs/bwa-mem3/issues/218)) ([50a3293](https://github.com/fg-labs/bwa-mem3/commit/50a329390753e77640449eafa564ecf13ade6ec3))
* **mem:** guard extension-buffer growth against int32 offset overflow ([#237](https://github.com/fg-labs/bwa-mem3/issues/237)) ([6acd6b4](https://github.com/fg-labs/bwa-mem3/commit/6acd6b43d4d1712b71f9244f85addc3ca8cd920b))
* **mem:** size sa_coord realloc in elements, not SMEM count ([#235](https://github.com/fg-labs/bwa-mem3/issues/235)) ([7fa501c](https://github.com/fg-labs/bwa-mem3/commit/7fa501c1a6e67d419b1a216f5c8b282385d518c6))
* **meth:** recover repeat placement via both-hypothesis mate rescue + PE MAPQ hardening ([#219](https://github.com/fg-labs/bwa-mem3/issues/219)) ([6705bbf](https://github.com/fg-labs/bwa-mem3/commit/6705bbfa89c2ab40f4fb81f2f6a6a9518c1cf35c))
* **meth:** scale --meth scoring defaults with the match score ([#227](https://github.com/fg-labs/bwa-mem3/issues/227)) ([9811767](https://github.com/fg-labs/bwa-mem3/commit/98117672a6bd0780a9a39ef8b4e50b4f1a6a539e))


### Performance

* **bandedSWA:** fewer ops in the AVX2/AVX-512 extend cores (x86-only) ([#255](https://github.com/fg-labs/bwa-mem3/issues/255)) ([d52842f](https://github.com/fg-labs/bwa-mem3/commit/d52842feef5b8c7cb6137e552c02c2234ddd206c))
* **bsw:** 128-bit (SSE/NEON) 16-bit prepass via byte-LUT + sign-extend ([#223](https://github.com/fg-labs/bwa-mem3/issues/223)) ([239a334](https://github.com/fg-labs/bwa-mem3/commit/239a334b0d6dcbc60ee4e76076353ea79e342479))
* **bsw:** AVX-512 16-bit prepass via 32-entry permutexvar LUT ([#222](https://github.com/fg-labs/bwa-mem3/issues/222)) ([0e8c0b6](https://github.com/fg-labs/bwa-mem3/commit/0e8c0b6674229243c26196e421caeb48580f2c23))
* **index:** parallel pread of the FM-index for faster startup ([#248](https://github.com/fg-labs/bwa-mem3/issues/248)) ([8d88fe5](https://github.com/fg-labs/bwa-mem3/commit/8d88fe5700be4bbbb757976b51a03bcd7e8b2032))
* **kswv:** fold the freed-cell pair into a per-row active_frread on the u16 kernels ([#254](https://github.com/fg-labs/bwa-mem3/issues/254)) ([eaf649f](https://github.com/fg-labs/bwa-mem3/commit/eaf649fcc5943d91f9d70bd4e215a6d489871bc5))
* **kswv:** hoist the freed-cell target into a per-row active_frread vector ([#252](https://github.com/fg-labs/bwa-mem3/issues/252)) ([fc0eb91](https://github.com/fg-labs/bwa-mem3/commit/fc0eb9132179ccac9d79ffe6c480951160582e60))
* **kswv:** hoist the u8 boundary test per-row on NEON and AVX-512 non-meth ([#253](https://github.com/fg-labs/bwa-mem3/issues/253)) ([a25e3b7](https://github.com/fg-labs/bwa-mem3/commit/a25e3b7bf7b3444cc0eadccce6243cd23279e076))
* **kswv:** skip the ref-boundary vbsl on all-real rows in 8-bit mate rescue (+7.5%) ([#244](https://github.com/fg-labs/bwa-mem3/issues/244)) ([78420a5](https://github.com/fg-labs/bwa-mem3/commit/78420a5553b85a7a3fbb98f61017354c8bf7e20a))
* **mem:** resolve SA lookups across reads, not per read ([#236](https://github.com/fg-labs/bwa-mem3/issues/236)) ([79a2425](https://github.com/fg-labs/bwa-mem3/commit/79a24254168c4cbef086dcfeb073ecbd5632e438))
* **meth:** score mate rescue with one read#-derived matrix, not both ([#224](https://github.com/fg-labs/bwa-mem3/issues/224)) ([1baa39b](https://github.com/fg-labs/bwa-mem3/commit/1baa39b17c69584263694fda5ddb666bcc65ad71))
* **meth:** vectorize both-hypothesis mate rescue on the batched kswv path ([#221](https://github.com/fg-labs/bwa-mem3/issues/221)) ([46aeaae](https://github.com/fg-labs/bwa-mem3/commit/46aeaaeb818ae8e5272f29ba8807e76db59f7d5b)), closes [#219](https://github.com/fg-labs/bwa-mem3/issues/219)
* **seed:** prefetch the correct cp_occ lines in the bwtSeed third round ([#242](https://github.com/fg-labs/bwa-mem3/issues/242)) ([c5e3827](https://github.com/fg-labs/bwa-mem3/commit/c5e3827df83b5dd85a998423d03cb93bec99263f))


### Documentation

* **best-practices:** add anti-patterns for marginally-mappable input ([#232](https://github.com/fg-labs/bwa-mem3/issues/232)) ([1344ab8](https://github.com/fg-labs/bwa-mem3/commit/1344ab86826cf6b3ba4a563bb4b482addb506428))
* **ext:** record the measured evidence behind the ungapped fast-path bound ([#233](https://github.com/fg-labs/bwa-mem3/issues/233)) ([878bda0](https://github.com/fg-labs/bwa-mem3/commit/878bda0972509f44aa2073bafd0fb51997002b33))
* **mem:** scope long-read claims to what actually works ([#240](https://github.com/fg-labs/bwa-mem3/issues/240)) ([ac090bc](https://github.com/fg-labs/bwa-mem3/commit/ac090bc13a3b2e37217b0989e204fce15f9fd07e))
* **meth:** correct --meth override claims and document -T 40 split filtering ([#226](https://github.com/fg-labs/bwa-mem3/issues/226)) ([50a8d3f](https://github.com/fg-labs/bwa-mem3/commit/50a8d3f7fb56a631ec030eef4edfd1042619710f))
* **profiles:** recommend --skip-contained-ext for short-read pipelines ([#241](https://github.com/fg-labs/bwa-mem3/issues/241)) ([37fa409](https://github.com/fg-labs/bwa-mem3/commit/37fa4098e5180a8a0b99e878b65095562ec3ec15))

## [0.6.0](https://github.com/fg-labs/bwa-mem3/compare/v0.5.0...v0.6.0) (2026-07-16)


### Features

* **version:** report whether mimalloc is the active allocator ([#217](https://github.com/fg-labs/bwa-mem3/issues/217)) ([2cd9fe9](https://github.com/fg-labs/bwa-mem3/commit/2cd9fe9c27185af98d2f6a0b59c04431a50eea0a))


### Performance

* **bam:** cut per-record work in the --bam writer (mem_aln_to_bam) ([#212](https://github.com/fg-labs/bwa-mem3/issues/212)) ([837f40e](https://github.com/fg-labs/bwa-mem3/commit/837f40e1e974217ee1c45f7a4ceea6b3b6c00821))
* **bsw:** drop dead per-row H1/H2 setup stores in the SW batch wrappers ([#211](https://github.com/fg-labs/bwa-mem3/issues/211)) ([039b09f](https://github.com/fg-labs/bwa-mem3/commit/039b09f8ecd11e724b098a1729d42703c2ce058d))
* **dedup:** drop provably-dead exact-duplicate passes in mem_sort_dedup_patch ([#205](https://github.com/fg-labs/bwa-mem3/issues/205)) ([c544258](https://github.com/fg-labs/bwa-mem3/commit/c5442582e44da347d8a81e9b58a70a18ed0467a4))
* **fmi:** arm64 lockstep for third-pass reseeding (bwtSeedStrategy) ([#215](https://github.com/fg-labs/bwa-mem3/issues/215)) ([c5f69ec](https://github.com/fg-labs/bwa-mem3/commit/c5f69ec0aaa8d2fae290228c7b24ee774f740d62))
* **kswv:** remove write-only Hmax scratch buffer from batched SW kernels ([#214](https://github.com/fg-labs/bwa-mem3/issues/214)) ([b14ef49](https://github.com/fg-labs/bwa-mem3/commit/b14ef4993ee9a60813b0412b8a5d5d40aa19b66b))
* **mem:** add unique-mapper fast paths to mem_chain_flt and mem_mark_primary_se ([#209](https://github.com/fg-labs/bwa-mem3/issues/209)) ([1700aab](https://github.com/fg-labs/bwa-mem3/commit/1700aabc263a8776dc12b66acbb566bda67a37ba))
* **mem:** drop redundant per-call scratch allocations in mem_gen_alt ([#216](https://github.com/fg-labs/bwa-mem3/issues/216)) ([3418525](https://github.com/fg-labs/bwa-mem3/commit/3418525750b15df76dd0d5c5d3634dab4c8f61d4))
* **mem:** pool per-read scratch in get_sa_entries_prefetch and mem_reg2aln ([#208](https://github.com/fg-labs/bwa-mem3/issues/208)) ([5747a13](https://github.com/fg-labs/bwa-mem3/commit/5747a131cde9c22490c5ace470b0903d395ad130))
* **mem:** remove dead/instrumentation work from the extension hot path ([#206](https://github.com/fg-labs/bwa-mem3/issues/206)) ([439be97](https://github.com/fg-labs/bwa-mem3/commit/439be9709844a0557ad01ec7cdf3b542e9acf66d))
* **seed:** replace sortSMEMs qsort with a counting sort by rid ([#207](https://github.com/fg-labs/bwa-mem3/issues/207)) ([4356b5c](https://github.com/fg-labs/bwa-mem3/commit/4356b5ce50348a2421b2b8e2517d12f642cfb8e8))
* **seed:** vectorize backwardExt occ-counting on arm64 (NEON) + hoist invariants ([#210](https://github.com/fg-labs/bwa-mem3/issues/210)) ([64a55a2](https://github.com/fg-labs/bwa-mem3/commit/64a55a25c18350a66a93438d64f3d93a77259a8a))


### Refactoring

* **mem:** static cleanup — remove dead code, silence int64 format warnings ([#213](https://github.com/fg-labs/bwa-mem3/issues/213)) ([8c57b7e](https://github.com/fg-labs/bwa-mem3/commit/8c57b7ef6b0ff45d3b6d1b17031c9f0c46879199))


### Documentation

* retitle LICENSE for BWA-MEM3 and add Fulcrum copyright ([#203](https://github.com/fg-labs/bwa-mem3/issues/203)) ([089a956](https://github.com/fg-labs/bwa-mem3/commit/089a956375b27372d812a757cc87663526126fc8))

## [0.5.0](https://github.com/fg-labs/bwa-mem3/compare/v0.4.0...v0.5.0) (2026-07-04)


### Features

* add opt-in --seed-order seed reordering (default off, byte-identical) ([#186](https://github.com/fg-labs/bwa-mem3/issues/186)) ([04749a1](https://github.com/fg-labs/bwa-mem3/commit/04749a16fb2e2a4f0bd8a318fc6bdd6439e2689f))
* add opt-in --smem-dedup (dedup identical SMEMs before chaining) ([#187](https://github.com/fg-labs/bwa-mem3/issues/187)) ([1384972](https://github.com/fg-labs/bwa-mem3/commit/1384972417677943b68b8292181017223ad27876))
* **mem:** add --adaptive-band (chain-geometry adaptive banding) for long reads ([#194](https://github.com/fg-labs/bwa-mem3/issues/194)) ([4fe92a6](https://github.com/fg-labs/bwa-mem3/commit/4fe92a6ea55ebe8617cabed79902bceeabecbd2c))
* **mem:** add --extend-mate-concordant; fix --fast --meth placement regression ([#195](https://github.com/fg-labs/bwa-mem3/issues/195)) ([c9ffef1](https://github.com/fg-labs/bwa-mem3/commit/c9ffef1551d13ef22b104a75c5be785857e01efa))
* **mem:** add --fast speed preset ([#189](https://github.com/fg-labs/bwa-mem3/issues/189)) ([a946af8](https://github.com/fg-labs/bwa-mem3/commit/a946af8fcd0309faed952662123f88d152b3b585))
* **mem:** add --max-extend-chains and bundle it into --fast ([#193](https://github.com/fg-labs/bwa-mem3/issues/193)) ([e39b3d4](https://github.com/fg-labs/bwa-mem3/commit/e39b3d497e3e10535b2d9eabb9bb7fa48d1c1379))
* **mem:** add --skip-contained-ext and enable it under --fast ([#192](https://github.com/fg-labs/bwa-mem3/issues/192)) ([2d2b2b4](https://github.com/fg-labs/bwa-mem3/commit/2d2b2b437b70cdc5c445ea83da7cb158af654cd1))


### Bug Fixes

* **bandedSWA:** 8-bit SW drops query-end gscore/gtle on zero-score-row exit ([#198](https://github.com/fg-labs/bwa-mem3/issues/198)) ([611e21b](https://github.com/fg-labs/bwa-mem3/commit/611e21b924d09ccbd7e2e3d18092a90dc798e4b2))
* **bandedSWA:** getScores{8,16} must not scribble padding past numPairs ([#199](https://github.com/fg-labs/bwa-mem3/issues/199)) ([9aae808](https://github.com/fg-labs/bwa-mem3/commit/9aae808c0a721bf88dfc4c486c8bf8b785cdd508))


### Performance

* **bandedSWA:** gate the getScores overshoot guard to sub-slice callers ([#201](https://github.com/fg-labs/bwa-mem3/issues/201)) ([162e909](https://github.com/fg-labs/bwa-mem3/commit/162e90923488fea4634c00a990156794940b9797))


### Refactoring

* **kswv:** drop duplicate F warm-up prefetch in kswv512_16 ([#191](https://github.com/fg-labs/bwa-mem3/issues/191)) ([6e4cf2b](https://github.com/fg-labs/bwa-mem3/commit/6e4cf2b34a527309e8dc675e941a9fd548feadf1))


### Documentation

* **changelog:** backfill the 0.4.0 breaking-change notice ([#183](https://github.com/fg-labs/bwa-mem3/issues/183)) ([e1c381a](https://github.com/fg-labs/bwa-mem3/commit/e1c381ad4b27e7e3bcf26dbbfeea130cff6e2af0))
* **changelog:** render the live changelog, not the frozen NEWS.md ([#184](https://github.com/fg-labs/bwa-mem3/issues/184)) ([12a46d8](https://github.com/fg-labs/bwa-mem3/commit/12a46d8317fd3dabb031f835348ebdf126e76601))
* **contributing:** document breaking-change commit footers ([#181](https://github.com/fg-labs/bwa-mem3/issues/181)) ([4ebd122](https://github.com/fg-labs/bwa-mem3/commit/4ebd1220ffda0a0da544bfe0a9bab94840d73a8c))
* **release:** describe the release-please flow, not manual tagging ([#182](https://github.com/fg-labs/bwa-mem3/issues/182)) ([fc0c4b6](https://github.com/fg-labs/bwa-mem3/commit/fc0c4b65f356e6571c9f33f563a13d9fc6bd3f3e))

## [0.4.0](https://github.com/fg-labs/bwa-mem3/compare/v0.3.0...v0.4.0) (2026-06-27)


### ⚠ BREAKING CHANGES

* **index:** `bwa-mem3 index` no longer writes the unpacked `.0123` reference file by default ([#177](https://github.com/fg-labs/bwa-mem3/pull/177)). `bwa-mem3 mem` now reconstructs reference bases from the packed `.pac` on demand ("pac-fetch") and ignores any `.0123` present, so the file is redundant for bwa-mem3 itself. External tools that read `.0123` directly — most notably sharing a single index with **bwa-mem2** — will break, since the expected file is now absent. To restore the old on-disk layout, re-run indexing with the new opt-in flag `index --emit-unpacked-ref`. Alignment output is byte-for-byte identical; the change is purely to the index artifact set.


### Features

* **mem:** --min-ext-len opt-in filter to skip extension of short seeds ([#169](https://github.com/fg-labs/bwa-mem3/issues/169)) ([13db252](https://github.com/fg-labs/bwa-mem3/commit/13db252ad4c7c39eff18bd3674430aac51570346))
* **meth:** native bisulfite (BS-seq) alignment via --meth (D3) ([#174](https://github.com/fg-labs/bwa-mem3/issues/174)) ([a0296b1](https://github.com/fg-labs/bwa-mem3/commit/a0296b1766f17aab85b720fef1cf7f3984735105))


### Performance

* **mem:** pac-fetch the reference from .pac instead of loading/building .0123 ([#177](https://github.com/fg-labs/bwa-mem3/issues/177)) ([9c4bbf2](https://github.com/fg-labs/bwa-mem3/commit/9c4bbf217d3cbf02143a2fbd9fb75329126d9010))
* **meth:** batched (SIMD) asymmetric mate rescue (closes [#173](https://github.com/fg-labs/bwa-mem3/issues/173)) ([#175](https://github.com/fg-labs/bwa-mem3/issues/175)) ([f146a18](https://github.com/fg-labs/bwa-mem3/commit/f146a18a32232a6ea05b040b10917a464a2d264c))


### Documentation

* **book:** document the libdeflate build prerequisite (incl. AL2023) ([#172](https://github.com/fg-labs/bwa-mem3/issues/172)) ([c2b6ec7](https://github.com/fg-labs/bwa-mem3/commit/c2b6ec78bc8fadb1aa63f99aee4f90671f840e7d))
* **book:** recommend -y 0 (drop 3rd-round seeding) as an opt-in speed knob ([#171](https://github.com/fg-labs/bwa-mem3/issues/171)) ([ca9ac1f](https://github.com/fg-labs/bwa-mem3/commit/ca9ac1f2289c200708193c3f6ebbe094f230d79d))
* collapse the mdbook sidebar into nested, foldable sections ([#180](https://github.com/fg-labs/bwa-mem3/issues/180)) ([c6ac47b](https://github.com/fg-labs/bwa-mem3/commit/c6ac47b9ebc3146144377f4a56e689b3fdf11946))
* deep mdbook cleanup — dedup, consolidate, and tighten ([#179](https://github.com/fg-labs/bwa-mem3/issues/179)) ([54d6d11](https://github.com/fg-labs/bwa-mem3/commit/54d6d1161c374d7eb7fcef0eaac7c1156fe0bfb4))
* **meth:** disclose collapsed-mode placement drift vs bwameth.py ([#178](https://github.com/fg-labs/bwa-mem3/issues/178)) ([96f29e2](https://github.com/fg-labs/bwa-mem3/commit/96f29e257e9acd9072caa246b1589c8943babc26))
* **settings-profiles:** note repeat-aggregating downstream caveat for -m 10 ([#168](https://github.com/fg-labs/bwa-mem3/issues/168)) ([38fd1ec](https://github.com/fg-labs/bwa-mem3/commit/38fd1ec9717e29cace9eac33bd643a7da001da4e))

## [0.3.0](https://github.com/fg-labs/bwa-mem3/compare/v0.2.2...v0.3.0) (2026-06-21)


### Features

* **bsw:** make the 8-bit h0-prefix seed unsigned [0,255] ([#151](https://github.com/fg-labs/bwa-mem3/issues/151)) ([9f51c5f](https://github.com/fg-labs/bwa-mem3/commit/9f51c5f521612a7c3e1c0dae9d71db38be0121b8))
* **bsw:** recover the 8-bit banded Smith–Waterman path for reads ≥128 bp ([#140](https://github.com/fg-labs/bwa-mem3/issues/140)) ([155a916](https://github.com/fg-labs/bwa-mem3/commit/155a91632de602663377197ff1168d200a24f344))
* **kswv:** AVX2 16-bit mate-rescue kernel (kswv256_16) ([#162](https://github.com/fg-labs/bwa-mem3/issues/162)) ([9107b82](https://github.com/fg-labs/bwa-mem3/commit/9107b825189da87822bccac152e4a98daf00aac1))
* **meth:** carry original-reference `@SQ` `M5`/`UR` and `@CO`/`@PG` into `--meth` headers ([#139](https://github.com/fg-labs/bwa-mem3/issues/139)) ([e94ad8b](https://github.com/fg-labs/bwa-mem3/commit/e94ad8b847b6637b95aea6dff3e07f560e22a532))
* **prof:** off-by-default --profile stage-timing instrumentation ([#152](https://github.com/fg-labs/bwa-mem3/issues/152)) ([83cf7ab](https://github.com/fg-labs/bwa-mem3/commit/83cf7ab9d8e4589354e16654726fbdfaa1b4b63c))
* **reader:** content-detecting FASTQ reader fast path (libdeflate BGZF) ([#128](https://github.com/fg-labs/bwa-mem3/issues/128)) ([cdd71bf](https://github.com/fg-labs/bwa-mem3/commit/cdd71bf4590cf2e1a5d908d6e852f780c93c3a8a))


### Bug Fixes

* **bsw:** bound getScores8/16 prefetch reads to the padding contract ([#150](https://github.com/fg-labs/bwa-mem3/issues/150)) ([87ed5d4](https://github.com/fg-labs/bwa-mem3/commit/87ed5d4a78b6b78789bca45be5649373576ee668))
* **fmi:** widen mem_lim to int64 and guard SA-entry allocations ([#156](https://github.com/fg-labs/bwa-mem3/issues/156)) ([2d18c1e](https://github.com/fg-labs/bwa-mem3/commit/2d18c1ed00de5e4a60fa31d15fec04c7b74877a0))
* **kthread:** drive kt_for with a persistent worker pool ([#154](https://github.com/fg-labs/bwa-mem3/issues/154)) ([26b24e7](https://github.com/fg-labs/bwa-mem3/commit/26b24e7bac9fd7f73921b902ba98a628776087b6))
* **meth:** emit `-R` read group as `@RG` header in `--meth` mode ([#137](https://github.com/fg-labs/bwa-mem3/issues/137)) ([ccd1fc5](https://github.com/fg-labs/bwa-mem3/commit/ccd1fc56d26bfd54ab1f9604845332353afd75a6))
* **seeding:** widen SMEM read positions from int16_t to int32_t ([#142](https://github.com/fg-labs/bwa-mem3/issues/142)) ([037c418](https://github.com/fg-labs/bwa-mem3/commit/037c418b3b3c49deeb41bd57e37eacc7895e6fca))
* **test:** make meth layer-2 FAIL diagnostics reachable under set -e ([#133](https://github.com/fg-labs/bwa-mem3/issues/133)) ([d2d6688](https://github.com/fg-labs/bwa-mem3/commit/d2d66880bce736900b81e7610cbae1d1556ba7ea))


### Performance

* **bsw:** AVX2 SIMD tuning for the Smith-Waterman kernels ([#161](https://github.com/fg-labs/bwa-mem3/issues/161)) ([458b216](https://github.com/fg-labs/bwa-mem3/commit/458b21653cb6f84808032360a85a78f291064a4e))
* **bsw:** NEON SIMD tuning for the Smith-Waterman kernels ([#160](https://github.com/fg-labs/bwa-mem3/issues/160)) ([d971ff0](https://github.com/fg-labs/bwa-mem3/commit/d971ff0694d8a90cf836dfff873534c9d3a160a4))
* **bsw:** prefetch next batch's ref/query in the AVX2 8-bit wrapper ([#163](https://github.com/fg-labs/bwa-mem3/issues/163)) ([e6082a0](https://github.com/fg-labs/bwa-mem3/commit/e6082a05fc6af07da26dae90210ea651b601dd91))
* **bsw:** short-circuit the inert per-row re-baseline scan ([#147](https://github.com/fg-labs/bwa-mem3/issues/147)) ([8e284e0](https://github.com/fg-labs/bwa-mem3/commit/8e284e0cf274e8c77c78457e372c1ab92de69f3f))
* **bsw:** vectorize the per-row epilogue side-channel loop ([#149](https://github.com/fg-labs/bwa-mem3/issues/149)) ([403aeb7](https://github.com/fg-labs/bwa-mem3/commit/403aeb76ad8ec2664736998c018a7e033af0c070))
* **fmi:** size SA-entry staging buffers to the exact write count ([#157](https://github.com/fg-labs/bwa-mem3/issues/157)) ([aa0fe33](https://github.com/fg-labs/bwa-mem3/commit/aa0fe3335c58badf97893fae32f67ff02f69217a))
* **read:** vendored zlib-ng inflate + chunk cap + 3rd pipeline worker ([#153](https://github.com/fg-labs/bwa-mem3/issues/153)) ([5cf89e3](https://github.com/fg-labs/bwa-mem3/commit/5cf89e3c60e01bec089183e511efa27327414035))
* **sw:** reassociate affine-gap recurrences on NEON (kswv + bandedSWA) ([#166](https://github.com/fg-labs/bwa-mem3/issues/166)) ([a02fcb4](https://github.com/fg-labs/bwa-mem3/commit/a02fcb446574d5b5d03abdbf73c9b129deead2d4))


### Refactoring

* **bsw:** derive extension gaps from H (standard Gotoh), not M ([#141](https://github.com/fg-labs/bwa-mem3/issues/141)) ([f715fbd](https://github.com/fg-labs/bwa-mem3/commit/f715fbd92b4c4acabe7b7ab8dde35d5ad7fe211c))
* **bsw:** drop the dead qlen[] parameter from the 8-bit kernels ([#143](https://github.com/fg-labs/bwa-mem3/issues/143)) ([42321df](https://github.com/fg-labs/bwa-mem3/commit/42321df6100f04451b8a4d5ed7f214ea28522ec8))
* **bsw:** remove dead SW code paths (SORT_PAIRS, non-CORE macros, SSE2 polyfill) ([#148](https://github.com/fg-labs/bwa-mem3/issues/148)) ([ad8937e](https://github.com/fg-labs/bwa-mem3/commit/ad8937ef05fb48992ca61be70c21d4b6e245a7b3))


### Documentation

* add memory budgeting and data-type tuning guide ([#145](https://github.com/fg-labs/bwa-mem3/issues/145)) ([7127d80](https://github.com/fg-labs/bwa-mem3/commit/7127d80f7204c7951bf74d8191a883c4e0f00a82))
* add situational --supp-rep-hard-cap 20 note for SV-aware pipelines ([#134](https://github.com/fg-labs/bwa-mem3/issues/134)) ([e20bc0e](https://github.com/fg-labs/bwa-mem3/commit/e20bc0e28d3501a732e9b1eba88a9920ec877bae))
* **perf:** refresh reference-architecture table to v0.3.0 (a02fcb4) ([#167](https://github.com/fg-labs/bwa-mem3/issues/167)) ([2cd7bfa](https://github.com/fg-labs/bwa-mem3/commit/2cd7bfa1cfb5392856905df3b88cebeda2a1d659))
* **perf:** what drives the speedup, full perf-PR catalog, and fix the stale RTD build ([#155](https://github.com/fg-labs/bwa-mem3/issues/155)) ([0b01fb7](https://github.com/fg-labs/bwa-mem3/commit/0b01fb73a2e9a8b9e8899f30b2afd94c9e6a1418))
* recommend -s 0 for --meth Pass-2 re-seeding in settings profiles ([#132](https://github.com/fg-labs/bwa-mem3/issues/132)) ([45e02e0](https://github.com/fg-labs/bwa-mem3/commit/45e02e0095f862c99eaf99273b2912ff2229ec9b))
* recommend a recent compiler on aarch64, with measured NEON numbers ([#165](https://github.com/fg-labs/bwa-mem3/issues/165)) ([b591684](https://github.com/fg-labs/bwa-mem3/commit/b59168479ddb0fddba86cd0eb0e61ee0a1c8fcb0))
* settings profiles (bwa drop-in vs recommended) ([#131](https://github.com/fg-labs/bwa-mem3/issues/131)) ([4d845c9](https://github.com/fg-labs/bwa-mem3/commit/4d845c92154d29f944191ec080009d916ce4b72b))

## [0.2.2](https://github.com/fg-labs/bwa-mem3/compare/v0.2.1...v0.2.2) (2026-06-08)


### Bug Fixes

* **lto:** pass explicit -flto=N on GCC to bypass jobserver under sandboxes ([#122](https://github.com/fg-labs/bwa-mem3/issues/122)) ([c6240a7](https://github.com/fg-labs/bwa-mem3/commit/c6240a74959e35a8fcbaa29a6f3b78c6a67ec7c3))
* **smem:** free lockstep SMEM caches at thread exit (closes [#116](https://github.com/fg-labs/bwa-mem3/issues/116)) ([#117](https://github.com/fg-labs/bwa-mem3/issues/117)) ([9454f10](https://github.com/fg-labs/bwa-mem3/commit/9454f106cba06ad3b139a01e5fc2b73a24356ce7))


### Performance

* **sort:** stabilize alnreg tie-breaks + drop in pdqsort at dedup-patch sort sites ([#123](https://github.com/fg-labs/bwa-mem3/issues/123)) ([85f8542](https://github.com/fg-labs/bwa-mem3/commit/85f8542080863c2fda9c198cb8743d18803e83e8))


### Documentation

* **bench:** inject generated divergence catalog + per-release concordance table ([#126](https://github.com/fg-labs/bwa-mem3/issues/126)) ([fea1c94](https://github.com/fg-labs/bwa-mem3/commit/fea1c9407a71b4e6c0efbd12aaa6a3a98b85861a))
* correct concordance claims and document supplementary-alignment divergence ([#125](https://github.com/fg-labs/bwa-mem3/issues/125)) ([8b2dc69](https://github.com/fg-labs/bwa-mem3/commit/8b2dc697c926c779b03be6369e8a08e95283b284))
* document bwa-mem3&lt;-&gt;bwa-mem2 non-bit-identity + auditable PR list ([#124](https://github.com/fg-labs/bwa-mem3/issues/124)) ([bffae5a](https://github.com/fg-labs/bwa-mem3/commit/bffae5a09267877fe514c458d4956b717bcefb8f))

## [0.2.1](https://github.com/fg-labs/bwa-mem3/compare/v0.2.0...v0.2.1) (2026-05-17)


### Bug Fixes

* **changelog:** strip preamble so release-please owns the file ([#112](https://github.com/fg-labs/bwa-mem3/issues/112)) ([56e580c](https://github.com/fg-labs/bwa-mem3/commit/56e580cf4f2515280440b2882a32c3a6a7b6d15c))
* **mapq:** propagate SMEM SA-count to seed n_hits so --supp-rep-hard-cap works ([#101](https://github.com/fg-labs/bwa-mem3/issues/101)) ([cca9d4f](https://github.com/fg-labs/bwa-mem3/commit/cca9d4f41023e501636d2b1ebd2d1e825f95e8e3))
* **smem:** track enc_qdb byte capacity separately from wsize_mem ([#100](https://github.com/fg-labs/bwa-mem3/issues/100)) ([ab922b6](https://github.com/fg-labs/bwa-mem3/commit/ab922b6af531ed4521b6cd9bd3c43a661d51a421))


### Documentation

* **readme:** add bioconda badges and install instructions ([#106](https://github.com/fg-labs/bwa-mem3/issues/106)) ([830276c](https://github.com/fg-labs/bwa-mem3/commit/830276ce01774805c20bfff69c63cfebab239166))
