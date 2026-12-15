# BAM and text I/O paths

## Parallel BAM reader: `SamFileMergeUtil`
Package `org.broadinstitute.dropseqrna.utils.readiterators` (+ `.parallel` internals: `BamDecodePool`, `ParallelBamReader`, `InterleavingSamRecordIterator`, `ReadMode`).

```java
SamHeaderAndIterator h = SamFileMergeUtil.mergeInputPaths(paths, maintainSort, SamReaderFactory.makeDefault(), readerThreads);
// ... h.iterator ...; h.iterator.close() stops the pool.  Overload with explicit ReadMode {AUTO, STOCK, POOL, ASYNC}.
```
- `numThreads == 1` = stock htsjdk reader, no pool. `ReadMode.AUTO`: pool, except one input with an empty sequence dictionary (unaligned) uses htsjdk async IO.
- One shared pool of `numThreads` daemon threads however many files are open. Records are fully decoded on the pool and are fresh objects bound to the caller's header in `next()`. Nothing opens until `iterator()`. `numThreads` counts pool threads: 2 = one reading + one decoding.
- Scaling: grows with the number of files read at once. One aligned file gains up to ~2 threads (compressed) / ~4 (uncompressed); one unaligned file gains little. Beyond ~4 threads rarely helps one tool.
- `maintainSort=true` reads all files concurrently and merges on the consumer thread (can cap scaling).
- `maintainSort=false` with `numThreads > 1` and several inputs **interleaves** inputs round-robin by 250-record batch, so record order depends on thread count. Use only in order-independent tools. Order-sensitive tools (byte-identical BAM output) use `maintainSort=true` or 1 thread.
- Batch 250 records, read-ahead = `numThreads` batches. Records in flight ~500-4000 is the sweet spot; 8000+ falls off a cliff.
- The `parallel` package must not parse BAM or use htsjdk internals (an htsjdk upgrade is coming); differential tests against htsjdk's own reader guard this.
- Wired tools (copy these): `GatherReadQualityMetrics`, `CountBarcodeSequences`, `CorrectScrnaReadPairs`, `SplitBamByCell`, `BamTagHistogram`, `SelectCellsByNumTranscripts`, `DigitalExpression`, `SingleCellRnaSeqMetricsCollector`. Not wired, reader-bound candidates: `DownsampleBamByTag`, `FilterBamByTag` (when few reads pass). Compute-bound tools (DetectDoublets, ACTS, GDAC) do not gain from the reader alone.
- Caller hazards: header-only callers never close the iterator; records retained after `next()` (never pool/reuse records); callers mutate the returned header (workers use a private copy, so add read groups etc. to the returned header before iterating); the same input may be opened several times; some factories request EAGERLY_DECODE; other factory options (reference, inflater factory) are not applied to parallel reads, only validation stringency.

## Codecs
- Picard installs Intel GKL (de)flater by default. `--USE_JDK_DEFLATER true --USE_JDK_INFLATER true` (misleading names) keep htsjdk 5's **libdeflate**. They also select the codec for non-BAM `.gz` written with `ParallelBgzfOutputStream`.
- libdeflate beats Intel at compression level 5; Intel beats it at level 1; level 0 is equal. The inflater flag helps compressed-input read-bound tools, nothing on level-0 BAMs.
- GATK-bundled modules (htsjdk < 5) have no libdeflate.
- Gotcha: if `java.io.tmpdir` is `noexec` (UGER nodes), GKL and jlibdeflate silently fall back to `java.util.zip`. Set `-Djava.io.tmpdir=<exec dir>` and check the banner (`Deflater: Intel; Inflater: Intel`).

## Writing BAMs
Writing a modified record costs 3-6x more than reading it (encode + deflate), so the single writer is usually the ceiling. Options, in order of preference (1 for many outputs, 3 for one ordered output at level >= 1, 2 for one ordered output with no spare threads):
1. **Batched writer** (built): `utils/batchwriter/BatchSinkGroup` + `BatchSink<T>` via `utils/SamWriterGroup` (`direct()` or `batched()`; `addOutput`, `write`, `getReadCount`, `close`). A shared pool writes batches; batches of one sink are written in order, different sinks concurrently; max 4 outstanding batches per sink; failures rethrow on the next hand-over/close. Hidden `WRITER_BATCH_SIZE` (default 1000). Parallelism is capped by the number of outputs (one output: more than ~2 threads adds nothing). Records are kept by reference: never mutate after `write`. Memory = outputs x 4 x batch records. Wired into `AbstractSplitBamClp` (`SplitBamByCell`, `CorrectAndSplitScrnaReadPairs`).
2. **htsjdk async writer** (`setUseAsyncIo(true)`): one writer thread, preserves order and bytes; the choice for a single ordered output (`CorrectScrnaReadPairs`). Thrashes with many outputs (one record per hand-over).
3. **`ParallelBamWriter`** (`utils.io`, built): the calling thread batches records, worker threads encode and compress each batch to finished BGZF bytes (htsjdk `BAMRecordCodec` + `BlockCompressedOutputStream`, no hand-made BGZF), and the calling thread writes the byte arrays to the file in batch order. Use it for a single ordered output where the writer is the ceiling, above all at compression level >= 1.
```java
SAMFileWriter out = WRITER_THREADS > 1
    ? ParallelBamWriter.open(header, presorted, OUTPUT, WRITER_THREADS)     // level from IOUtil.getCompressionLevel() (Picard --COMPRESSION_LEVEL)
    : new SAMFileWriterFactory().setUseAsyncIo(NUM_THREADS > 1).makeSAMOrBAMWriter(header, presorted, OUTPUT);   // the tool's old line, unchanged
```
   - Wired (hidden `--WRITER_THREADS`, default 1, compile- and default-path-tested only, parallel path not benchmarked outside `MarkChimericReads`): `MarkChimericReads`, `CorrectScrnaReadPairs`, `TagReadWithGeneFunction`, `DiscoverMetaGenes`, `TagBamWithReadSequenceExtended`, `FilterBam`, `FilterBamByTag`, `TrimStartingSequence`, `PolyATrimmer`. Hazard fixes made while wiring: `FilterBamByTag`, `TrimStartingSequence`, `PolyATrimmer` read the record (tag counts, progress logger) after `addAlignment`; those reads now happen before it. `DiscoverMetaGenes` writes with `presorted=false` and also feeds the writer through a `SamWriterSink` from the iterator, so it must stay single-threaded on the add side.
   - Model wiring: `MarkChimericReads` (hidden `--WRITER_THREADS`, default 1, validated >= 1; `testWriterThreadsGiveSameOutputAtCompressionLevel2` runs 1 and 4 threads and compares records). Keep the old branch at 1 so default behaviour and bytes do not change.
   - `open(...)` falls back to the stock htsjdk writer, with a warning in the log, for 1 thread, a name not ending in `.bam`, `--CREATE_INDEX true` or an MD5 file (they need virtual offsets while writing). Check the tool's `CREATE_INDEX` (Picard default is true; production passes false) or the threads do nothing. A separate index step after close is possible (`BAMIndexer`) but not built.
   - Same records and header, but different compressed bytes and block boundaries (batches), and `VN` becomes the current SAM version. Anything keyed on output md5 (`-resume` caches, md5 checks) sees a change; compare records, not file md5.
   - Hazards to grep for in a tool before wiring it: the record is changed after `addAlignment`; the same record object goes to two writers; `presorted=false` (works, but the sort happens inside `close()`). Records are held by reference until encoded.
   - Memory: up to 2 x threads batches of 1000 records in flight; about +0.3 to +2 GB peak RSS was seen at 4 threads on a 100M-read slice.
   - How it is built (htsjdk 5.0.1 facts it relies on; recheck after an htsjdk upgrade): extends the public `SAMFileWriterImpl` (so the unsorted `presorted=false` path, the out-of-order check and progress logging come from htsjdk). The header is written with the public static `BAMFileWriter.writeHeader(OutputStream, SAMFileHeader)`, which leaves complete BGZF blocks and no end-of-file block. Each worker makes one `BAMRecordCodec` (not thread safe, one per worker; it only reads the shared header) writing into its own `BlockCompressedOutputStream` over a byte array, closed with `close(false)` (no EOF block); the end-of-file block is made by an empty stream closed with `close(true)`. Trap: calling `close()` after `close(boolean)` writes a second EOF block, so close each stream once (no try-with-resources). There is no BGZF constant, CRC or deflate code in the source and there must not be (the repo rule: library calls only). The compression level and deflater come from `IOUtil.getCompressionLevel()` and the process-wide deflater factory that `--USE_JDK_DEFLATER` sets.
   - Unchanged records are copied cheaply by htsjdk: a `BAMRecord` read from a BAM and never modified re-encodes from its original bytes; any setter, or a reader opened with `EAGERLY_DECODE`, forces a full re-encode. The pooled `SamFileMergeUtil` reader keeps the original bytes; `ReadMode.ASYNC` and about ten other readers use `EAGERLY_DECODE` (`grep -rn EAGERLY_DECODE src/java`).
   - Results (`MarkChimericReads`, first 100M reads of a 136 GB coordinate-sorted tagged BAM, 16-core Mac, libdeflate, `-Xmx16g`, no report, no index; pass 1 = UMI sort and chimeric map, ~90 s whatever the writer; pass 2 = re-read and write the BAM):

     | level | file GB | wall stock / 2 writers / 4 writers (s) | pass 2 stock -> 4 writers (s) |
     |---|---|---|---|
     | 0 | 31.7 | 143 / 132 / 130 | 51.5 -> 38 |
     | 1 | 4.18 | 157 / 128 / 124 | 67 -> 35 |
     | 2 | 4.13 | 184 / 139 / 125 | 93 -> 33 |
     | 5 | 3.81 | 198 / 147 / 126 | 107 -> 34 |

     Readers (level 2, 4 writers): 1 reader (the plain htsjdk reader, not a one-thread pool) 184 s; 2 readers 123 s; 4 readers 125 s. Record and header md5 were identical to the stock writer in every run; peak RSS 7.8-11.6 GB. Reading: with 4 writer threads wall is the same at every level because the calling thread's own work (read, mark, hand over, write the file) then bounds pass 2, so level 1-2 gives files ~8x smaller than level 0 at no wall cost when cores are spare, and the single-writer penalty of higher levels disappears. The 2-reader pool is as good as 4. Choose the reader/writer split on the real VM: the Mac has 16 cores and cannot show oversubscription (a GCP n2-standard-4 has 4 hyperthreaded vCPUs and the heap is 80% of 16 GB).
   - Benchmark recipe: make level-N slices with `samtools view -b --output-fmt-option level=N` (`-l` is a library filter and silently writes zero reads); run the tool once per setting with a fixed reader count, record wall, user CPU, pass times from log timestamps and peak RSS (`/usr/bin/time -l`), compare `samtools view | md5` of records and the header minus `@PG`, and delete each output BAM after checking. Repeat only the baseline twice; if the spread is under 10%, single runs are enough.
   - Sorting writers keep a `SortingCollection` in front (the base class does it).

## Order-preserving record-level parallelism: `OrderedConcurrentMapper` + `BatchingIterable`
Model: `TagReadWithGeneFunction.tagReadsConcurrently`. The calling thread reads, `BatchingIterable<T>` groups records, `OrderedConcurrentMapper` maps batches on `numThreads-1` workers, and a consumer thread emits in input order (writer on the consumer).
- Map **batches (~1000)**, never single records. Set `withMaxItems` to a few x workers (default 500k is far too large).
- `--NUM_THREADS N` there = N workers (+ reader + writer). N=1 is the original serial code and the reference for equivalence tests.
- Per-record logic is a small class owned per worker (`withPerThreadFactory`): immutable config shared, mutable metrics per worker and merged at the end (long counts and doubles of whole numbers merge exactly).
- Audit shared singletons for lazy unsynchronized init (`AnnotationUtils` now uses the holder idiom).
- The ceiling is usually the single writer: ~2 workers saturate it.

## Big gzip text reports: `ParallelBgzfOutputStream` (`utils.io`)
```java
OutputStream out = ParallelBgzfOutputStream.openFileForWriting(file, numThreads);   // .gz name -> parallel BGZF, otherwise plain file
// or new ParallelBgzfOutputStream(underlying, level, numThreads[, blockSize])
```
- Output is BGZF (valid gzip): one `BlockCompressedOutputStream` per 1 MiB chunk plus one end-of-file block. Decompressed data equals `GZIPOutputStream`'s; compressed bytes differ.
- htsjdk public API only; no gzip framing, CRC or deflate code, no direct jlibdeflate import (runtime-scope in htsjdk; a direct variant was built and rejected).
- Trap: `BlockCompressedOutputStream.close()` after `close(boolean)` writes a SECOND EOF block; close each chunk exactly once (no try-with-resources).
- `numThreads == 1` compresses inline; more use a pool and the caller writes blocks in order (at most 2 x numThreads in flight). Worker failures are rethrown from `write`/`close`; `close()` is required.
- Wiring: add `--NUM_THREADS`, open the output with `openFileForWriting`, keep a 1 MiB `BufferedOutputStream` between any `PrintStream` and it (an unbuffered `PrintStream` makes one syscall or JNI `deflate` per line), log progress with htsjdk `ProgressLogger` (`record(cellBarcode, 0)` is the convention for non-BAM records). The `--NUM_THREADS` help text and class Javadoc must say the codec flags apply to this output too.
- `IOUtil.slurpLines(File)` does NOT decompress; use `IOUtil.openFileForReading` + `BufferedReader` to read a `.gz` in tests.
- `NUM_THREADS == 1` keeps the tool's original writer (identical compressed bytes); above 1 use `ParallelBgzfOutputStream`. A text tool whose parse/collapse/format stays on the calling thread flattens at 2 compression threads (`ChimericReportEditDistanceCollapse`: 49.8 s -> 31.5 s at 2, 31.7 s at 4), so recommend 2.
