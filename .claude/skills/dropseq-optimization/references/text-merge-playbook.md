# Playbook: large text merges (sorted gzip reports -> one report)

Worked example: `MergeUMIReadIntervals` (10 inputs, 635M rows, 47 GB text). 994 s -> 403 s on 1 thread, 145 s on 2, 112 s on 8; CPU 980 s -> ~400 s. Same recipe for the next merge tool (see "Still unaddressed" in [hotspots](hotspots-and-dropped.md)).

## Steps, in the order that paid
1. **Baseline first.** Build the old code in its own install dir; run it once on the full data (this is the PR's reference row: wall, user CPU, RSS, and the output used for identity checks) and on a slice cut at cell boundaries. Slice runs are ~1/6 of the cost and track the full run.
2. **JFR the old code on the slice** (`jdk.ExecutionSample` plus `jdk.NativeMethodSample`). Expect: output `Deflater.deflate` dominates (native samples ~8x inflate), then String creation, a per-row `HashMap` field lookup in `TabbedTextFileWithHeaderParser`, `readLine`.
3. **Single-thread fixes (no threads yet).** Replace the per-row parser/field map with: read the header once, find the key column by name, split off only the key (first-field `substring`), pass the line through unchanged. 11% on its own. Merge by run: one `PriorityQueue` poll and re-add per key group (all consecutive rows of a cell), not per row.
4. **Output through `ParallelBgzfOutputStream`** (see [bam-io](bam-io.md)), libdeflate, even at 1 thread. Half of the CPU disappears (130 -> 66 s user on the slice) because libdeflate is much cheaper than `GZIPOutputStream`. The user decided "always libdeflate" for this tool: no old-writer branch at `NUM_THREADS == 1`. Ask which they want for a new tool; compressed bytes differ either way, decompressed data is identical.
5. **Read-ahead per input** with `BatchedReadAheadIterator` ([threading E](threading-patterns.md)): 2000 lines per batch, 8 batches ahead per file. Depth is the lever (1 batch ahead left every thread under 50% busy; sweep was flat).
6. **Split threads**: `NUM_THREADS >= 4` -> 2 readers + the rest writers; below 4 all threads are writers. Hidden `READER_THREADS`/`WRITER_THREADS` (given together) for the sweep. Sweep the split on the slice once (R:W 0:2, 1:2, 2:2, 2:4, 4:4 ...), then only 2/4/8 threads on the full data.
7. **Stop** when the calling thread (merge + `BufferedWriter` copy) is the floor: ~19 s on the 100M-row slice from 4 to 8 threads. Moving it needs a different design and the gain beyond 2 threads is small.

## Findings that generalize
- Output compression is the biggest cost, input inflate second; the merge itself is cheap. Fix the codec before threading.
- Full-data scaling (user CPU stays ~400 s): 1 -> 2 threads -64% wall, 2 -> 4 -6%, 4 -> 8 -18%. **Recommend 2 CPUs.** `NUM_THREADS == 4` has the same 2 compression threads as 2 plus 2 readers, so it gains little; do not read it as a failed doubling.
- Character set: ISO-8859-1 byte-for-byte pass-through vs default UTF-8 was an A/B with no measurable difference (0.1-0.3 s). Not worth it; use the standard reader.
- Slice results transfer to full data for ordering and identity, not for absolute RSS or the marginal gain per doubling (slice said -13% per doubling; full data was -6% / -18%). Run the final table on full data.
- Memory: RSS follows the heap cap, not live data. Full data, 2 threads: 4g heap 2129 MB, 1500m 2130 MB, 1g 1408 MB RSS; wall 145 / 148 / 151 s. Native overhead ~400 MB (buffers, stacks, metaspace). A 256 MB heap works on the slice at 8 threads. Production gives the JVM 80% of the task's memory (not of the VM), so check the heap-limited runs before choosing task memory and machine: here n2-standard-2 (2 CPU, 8 GB, task 4 GB) rather than the old 2 CPU / 16 GB.
- Assumption to state in the PR: no key (cell) appears in two inputs. With overlap the output stays key-sorted but rows of a key group per file.

## Verification recipe
- Identity: `gzip -dc out | grep -v '^#' | md5` for the old output and each new output, in parallel in one background script; compare to the old output's md5.
- Tests: end-to-end at 1 and 4 threads, fewer readers than inputs, invalid thread args, and **keys interleaved across inputs** (file 2's cell sorts between file 1's cells; the usual one-cell-per-file test data cannot catch a broken group-by-key). For the grouping mutation use `|| true` (an `&& false` mutation is an equivalent mutant: per-row polling is also correct).
- Report: table of code/threads, wall, user CPU, wall x N, peak RSS, speedup, identity; marginal gain per doubling; heap-limited RSS table; machine recommendation.
