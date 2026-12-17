# Verification, tests and benchmark recipes

## Commands
```
cd /Users/nemesh/dropseqrna/transcriptome_java/public
./gradlew --offline :dropseq:installDist -q                 # builds dropseq/build/install/dropseq
./gradlew --offline :dropseq:test --tests '*Name'           # targeted; full suite ~70 s
JAVA_OPTS=-Xmx8g dropseq/build/install/dropseq/bin/dropseq <Program> --USE_JDK_DEFLATER --USE_JDK_INFLATER ...   # JAVA_OPTS and DROPSEQ_OPTS reach the JVM
```
Results: `dropseq/build/test-results/test/TEST-*.xml` (`tests= skipped= failures= errors=` on the `<testsuite>` line). Inspect library APIs with `javap -p -cp dropseq/build/install/dropseq/lib/htsjdk-5.0.1.jar <class>` (no sources jar). Edit with Edit, not `sed -i`.

## Tests (few, critical, end to end)
- Favor integration tests that run the real code: real files, the tool's `doWork`, read the output back as a consumer would. No boundary/size permutations or tests of unimportant parts.
- Per threaded tool: the same end-to-end case at 1 and 4 threads (compare to the same expected output), a multi-input case when relevant, and `NUM_THREADS < 1` rejected via `customCommandLineValidation` (protected: the test sits in the tool's package). `@Argument(minValue = 1)` is not enforced by the parser.
- Mutation-check each new test (break the code, e.g. deliver batches out of order or remove backpressure, and see it fail). Use the build exit status and delete the old result XML first: a failed compile leaves old XML that looks like a pass. If mutating a value fails no test, add the output assertion first.
- Compare data, not bytes: decompressed text, records, header minus `@PG`. Out-of-order hook for deterministic completion order: a package-private `beforeBatchDecode(int)`-style callback (see `ParallelVCFReaderTest`, `ParallelBamReaderTest`).

## Slices and baselines
- Iterate on a slice, finish on the full data. Slice by cell barcode, not by reads from the top of the file, so all alignments of a read stay together: `samtools view -D XC:<barcodes> -b`, taking every 4th barcode of the `BamTagHistogram` output (`count<TAB>barcode`). Use a slice with ALL read counts for anything touching cell selection. Slices of the benchmark BAM: `/downloads/SELECT_CELLS_BY_NUM_TRANSCRIPTS/slice25` and `slice25all` (`barcodes25.txt` beside the BAM).
- Slice a BAM via SAM text (`samtools view -h | awk`, or `head -n` on SAM lines), never `head` the BAM stream. `samtools view -l` is a library filter and silently drops reads. `samtools view -u` makes level-0 BAMs.
- Baseline the OLD code with a git worktree of master built separately (`git worktree add <scratch>/base HEAD`, build there), so old and new run from the same inputs and flags. Remove the worktree afterwards.

## Benchmarks
- Compare one variable at a time; read `@Argument` defaults and the log echo before comparing runs. Run-to-run noise is 5-15%; repeat and rotate order, state whether the page cache is warm. Slice runs: differences under ~15 s are noise.
- Launch each benchmark as its own background task: run the script itself with `run_in_background` (not `nohup &` in a shell), put outputs in the user's monitoring directory (`/downloads/SELECT_CELLS_BY_NUM_TRANSCRIPTS/...`) when asked, and check the output files when reporting status. Don't poll.
- Record wall, user CPU, wall x N, peak RSS (`/usr/bin/time -l`). Production reads the central `workflow.log` (per-step logs can be truncated); `/tmp` is noexec on UGER.

- Name the baseline of every claimed gain. Take per-phase times from the INFO log of both runs and subtract against the run that differs by exactly that one change: a phase that already dropped in the baseline (an earlier change) is not the new change's gain. If one side ran with JFR and the other did not, the measured gain is a floor.
- Keep one copy of the install dir per variant (`cp -R dropseq/build/install/dropseq <bench>/jars/<variant>`, master from a `git worktree`) and run benchmarks from those copies, so editing and rebuilding never disturbs a running benchmark and each run says which code it was. Confirm the jars differ (`unzip -p lib/dropseq.jar <class> | md5`).

## Output identity
- Compare decompressed data without `#` lines; the header records the output path, so md5 of the whole decompressed file differs between runs. At full size run the `gzip -dc | grep -v '^#' | md5` for each output in parallel in one background script.
- A mutation that survives may be an equivalent mutant (e.g. removing the core itself from the set in an ED 1 collapse): argue why and say so, do not add a contrived test.
- A difference between two builds on the full data may need the whole file's sort-chunk layout, so a BAM sliced by cell barcode (a few cells) may not reproduce it. Bisect by region instead: `samtools index`, then `samtools view -b shard.bam chr2 chr4` (17 s), and run both builds on it (minutes). Then look at the actual group with a TEMPORARY debug log (log the records of one read name in `resolveMultiMappers`; build it into a throw-away jar, restore the source) and compare it between `NUM_THREADS 1` and `> 1`, which differ only by the sort implementation.
- Tie-order unit tests must interleave the ties inside a chunk (`key = i % 1000` with 500k per chunk); adjacent ties or ties one per chunk look stable for every implementation.
- Slice a cell-sorted text report at a cell boundary (head N lines, drop the trailing partial cell), not by raw line count.
- Paths in a pasted command may no longer exist (data dirs get renamed): check inputs first and report substitutions.
- After a squash merge, local master may hold your earlier commit that is now inside the squash: check the file content matches `origin/master`, then reset local master to it before branching; delete the squashed branch with `-D`.
- Text/`.gz`: `cmp <(gzip -dc a.gz) <(gzip -dc b.gz) && echo IDENTICAL`, or `gzip -dc f | md5` on each in parallel. Use `gzip -dc`, not `zcat`, on macOS. Exclude `#` command/header lines (`grep -v '^#'`).
- BAM: `samtools view` records identical, header minus `@PG`, metrics/manifest minus `#` lines. At full size do NOT `cmp` two `samtools view` pipes (far too slow): run `samtools view -@3 f | md5` on each BAM in parallel and compare.
- Profile the whole tool before attributing time. Slicing only the BAM (not the VCF) made the VCF look like 67% of runtime; slice every large input or run the full size once.
- JFR runs perturb time: report final before/after timings from separate clean runs (no JFR), and say which "before" numbers come from the user's runs.
- Reference outputs from another host (cloud VM, Docker) can differ in the last printed digit of floating-point values. Compare against an output produced on this machine first (byte `cmp` of `.vcf.gz` and `.tbi`, which is fast); explain any remaining diffs as summation order only after checking the other columns are unchanged.
- A hidden `BAM_DECODE_THREADS`-style arg defaulting to `min(NUM_THREADS, 2)` is the convention for tools that only need the BAM reader threaded (one aligned file gains up to ~2 threads).
- Tests: if a test directory's XML is stale, rerun with a fresh results directory; test-name patterns that report fewer tests than expected usually mean stale XML.
- Offline gradle fails after adding a dependency: rebuild online once.
- Default branch of the public repo is `master`, not `main`.
