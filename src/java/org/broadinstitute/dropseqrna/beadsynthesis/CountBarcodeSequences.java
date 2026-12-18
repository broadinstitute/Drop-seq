/*
 * MIT License
 *
 * Copyright 2023 Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */
package org.broadinstitute.dropseqrna.beadsynthesis;

import com.google.common.collect.Iterators;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.metrics.MetricBase;
import htsjdk.samtools.metrics.MetricsFile;
import htsjdk.samtools.util.*;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.Hidden;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.dropseqrna.cmdline.CustomCommandLineValidationHelper;
import org.broadinstitute.dropseqrna.cmdline.DropSeq;
import org.broadinstitute.dropseqrna.utils.BaseRange;
import org.broadinstitute.dropseqrna.utils.FileListParsingUtils;
import org.broadinstitute.dropseqrna.utils.FilterBamByTag;
import org.broadinstitute.dropseqrna.utils.PackedBarcodeMap;
import org.broadinstitute.dropseqrna.utils.PerFileWorkers;
import org.broadinstitute.dropseqrna.utils.editdistance.PackedBarcodeSet;
import org.broadinstitute.dropseqrna.utils.ProgressLoggingIterator;
import org.broadinstitute.dropseqrna.utils.readiterators.SamFileMergeUtil;
import org.broadinstitute.dropseqrna.utils.readiterators.SamHeaderAndIterator;
import picard.cmdline.CommandLineProgram;
import picard.cmdline.StandardOptionDefinitions;

import java.io.File;
import java.io.IOException;
import java.io.Writer;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.AtomicReference;
import java.util.concurrent.atomic.LongAdder;
import java.util.function.BiConsumer;

@CommandLineProgramProperties(
        summary = "Produce a histogram of the unique sequences for a given {read number, base range}.",
        oneLineSummary = "Produce a histogram of the unique sequences for a given {read number, base range}.",
        programGroup = DropSeq.class
)
public class CountBarcodeSequences
        extends CommandLineProgram {
    @Argument(doc = "One of more paired-end BAMs or bam_lists.", shortName = StandardOptionDefinitions.INPUT_SHORT_NAME)
    public List<File> INPUT;

    @Argument(doc = "From which read in the pair should the barcode sequence be extracted. Must be 1 or 2.")
    public int BARCODED_READ;

    @Argument(doc = "Base range to extract, seperated by a dash.  E.g 1-4.  Can extract multiple ranges by separating them by a colon.  For example 1-4:17-22 extracts the first 4 bases, then the 17-22 bases, and glues the sequence together into a single sequence for a tag.")
    public String BASE_RANGE;

    @Argument(doc = "Histogram of barcode sequences.", shortName = StandardOptionDefinitions.OUTPUT_SHORT_NAME)
    public File OUTPUT;

    @Argument(doc = "List of expected barcodes, one per line.  if this is specified, only barcodes in this list will be emitted.",
            optional = true)
    public File ALLOWED_BARCODES;

    @Argument(doc = "Add this value to the observed count of every barcode in the allow list.  The effect is to make " +
            "every barcode in the allow list observed at least once.")
    public int ALLOWLIST_PSEUDOCOUNT = 0;

    @Argument(doc = "Number of threads used to read and decode the input BAMs and to count barcodes.  With 1, the calling thread does everything, as before.  With more, the threads are split between reading and counting.  Records are handed to the counting threads in batches.")
    public int NUM_THREADS = 1;

    private static final int BATCH_SIZE = 1000;

    @Argument(doc = "Read each input BAM whole on its own thread, with an ordinary reader, counting on that same thread, instead of " +
            "decoding with a shared pool of reader threads.  Much faster when there are about as many inputs as threads, but uses more memory per thread " +
            "and cannot split a single input.  By default the choice is made from the number of inputs and NUM_THREADS: the pool if " +
            "there are at least 3 inputs per thread, or a single input, or per-file would use fewer than half of NUM_THREADS; otherwise per-file " +
            "with only as many threads as are useful (inputs / rounds).  Set true or false to force.  READER_THREADS and COUNTING_THREADS are ignored when per-file is used.",
            optional = true)
    public Boolean PER_FILE_READERS;

    @Hidden
    @Argument(doc = "For tuning: the number of threads that read and decode the input BAMs, at least 1.  Must be given " +
            "together with COUNTING_THREADS, and then NUM_THREADS is ignored.  By default NUM_THREADS is split " +
            "between reading and counting.", optional = true)
    public Integer READER_THREADS;

    @Hidden
    @Argument(doc = "For tuning: the number of threads that count barcodes.  With 0, the calling thread counts.  Must " +
            "be given together with READER_THREADS.", optional = true)
    public Integer COUNTING_THREADS;

    private final Log log = Log.getInstance(CountBarcodeSequences.class);

    @Override
    protected String[] customCommandLineValidation() {
        IOUtil.assertFileIsWritable(OUTPUT);
        if (ALLOWED_BARCODES != null) {
            IOUtil.assertFileIsReadable(ALLOWED_BARCODES);
        }
        final ArrayList<String> list = new ArrayList<>(1);
        if (NUM_THREADS < 1) {
            list.add("NUM_THREADS must be at least 1.");
        }
        if ((READER_THREADS == null) != (COUNTING_THREADS == null)) {
            list.add("READER_THREADS and COUNTING_THREADS must be given together.");
        } else if (READER_THREADS != null && (READER_THREADS < 1 || COUNTING_THREADS < 0)) {
            list.add("READER_THREADS must be at least 1 and COUNTING_THREADS at least 0.");
        }
        if (BARCODED_READ != 1 && BARCODED_READ != 2) {
            list.add("Invalid BARCODED_READ value: " + BARCODED_READ);
        }
        return CustomCommandLineValidationHelper.makeValue(super.customCommandLineValidation(), list);
    }

    @Override
    protected int doWork() {
        INPUT = FileListParsingUtils.expandFileList(INPUT);
        if (INPUT.isEmpty()) {
            throw new RuntimeException("At least one INPUT must be specified.");
        }
        INPUT.forEach(IOUtil::assertFileIsReadable);
        List<BaseRange> baseRanges = BaseRange.parseBaseRange(this.BASE_RANGE);
        final Set<String> allowedBarcodes = readAllowedBarcodes(BaseRange.getTotalRangeSize(baseRanges));
        final BarcodeCounts counts = createCounts(allowedBarcodes, BaseRange.getTotalRangeSize(baseRanges));

        final List<Partial> partials = countPartials(planThreads(), baseRanges, counts);
        writeMetrics(partials, counts);
        return 0;
    }

    /**
     * Read all the INPUTs and count their barcodes as the plan says.
     * @return the counts of each counting thread, to be summed: one per per-file thread started, one per counting
     * thread, or a single one if the calling thread counts
     */
    private List<Partial> countPartials(final ThreadPlan threads, final List<BaseRange> baseRanges, final BarcodeCounts counts) {
        if (threads.perFileThreads() > 0) {
            return PerFileWorkers.run(IOUtil.filesToPaths(INPUT), threads.perFileThreads(), counts::newPartial,
                    (path, partial) -> countFile(path, baseRanges, counts, partial));
        }
        final SamHeaderAndIterator headerAndIterator = SamFileMergeUtil.mergeInputPaths(
                IOUtil.filesToPaths(INPUT), false, SamReaderFactory.makeDefault(), threads.readerThreads());
        try {
            final Iterator<SAMRecord> it = new ProgressLoggingIterator(headerAndIterator.iterator, new ProgressLogger(log, 10000000));
            if (threads.countingThreads() == 0) {
                final Partial partial = counts.newPartial();
                countRecords(it, baseRanges, counts, partial);
                return List.of(partial);
            }
            return countInParallel(it, threads.countingThreads(), baseRanges, counts);
        } finally {
            CloserUtil.close(headerAndIterator.iterator);
        }
    }

    /** Read one whole BAM with an ordinary single-threaded reader and count its barcodes into the partial. */
    private void countFile(final Path path, final List<BaseRange> baseRanges, final BarcodeCounts counts, final Partial partial) {
        try (SamReader reader = SamReaderFactory.makeDefault().open(path);
             CloseableIterator<SAMRecord> it = reader.iterator()) {
            countRecords(new ProgressLoggingIterator(it, new ProgressLogger(log, 10000000)), baseRanges, counts, partial);
        } catch (IOException e) {
            throw new RuntimeIOException(e);
        }
        log.info("Finished " + path.getFileName());
    }

    /**
     * How the threads are used.
     * @param perFileThreads if above 0, read each input whole on its own thread with this many threads, and ignore the others
     * @param readerThreads for the pooled reader, threads that read and decode the BAMs
     * @param countingThreads for the pooled reader, threads that count barcodes.  With 0, the calling thread counts.
     */
    record ThreadPlan(int perFileThreads, int readerThreads, int countingThreads) {}

    /**
     * Choose the reading mode and split the threads.  Logs the choice.
     * <ul>
     * <li>PER_FILE_READERS, if given, forces per-file (true, with NUM_THREADS threads) or the pooled reader (false).
     * READER_THREADS and COUNTING_THREADS, if given, force the pooled reader with exactly that split.</li>
     * <li>Otherwise {@link PerFileWorkers#perFileThreadsOrPool} chooses from the number of inputs and NUM_THREADS.</li>
     * <li>For the pooled reader with no explicit split: with up to 3 threads all of them read and the calling thread
     * counts; with more, NUM_THREADS / 4 threads count and the rest read.</li>
     * </ul>
     * Measured with 8 compressed, unaligned inputs (1.83 billion records, 3 million allowed barcodes) and 4 threads or
     * fewer, in seconds, for readers + counting threads:
     * <pre>
     *   2 readers + 0 counting: 301     1 reader  + 1 counting: 549
     *   2 readers + 2 counting: 303     3 readers + 1 counting: 210-219
     *   2 readers + 4 counting: 300     3 readers + 3 counting: 210
     *   2 readers + 6 counting: 302     3 readers + 5 counting: 209
     *   1 reader  + 3 counting: 538     4 readers + 0 counting: 269
     *   2 readers + 1 counting: 301     3 readers + 0 counting: 250
     * </pre>
     * With less than 4 threads, it's more optimal to add read threads to feed the main process.  Once there are 4 total
     * threads, a counting thread is worth having.  With 8 threads in total (a different, slower machine, packed keys and per-thread
     * partials), readers + counting: 7+1 490, 6+2 321, 5+3 368, 4+4 424, 3+5 561, so about 1 counting thread per 4.
     * Per-file with 8 threads on the 8 inputs took 253-281, with 4 threads 481, with 2 threads 883; the pool with 2 threads 780.
     */
    ThreadPlan planThreads() {
        final int inputs = INPUT.size();
        final int perFileThreads;
        if (PER_FILE_READERS != null) {
            perFileThreads = PER_FILE_READERS ? Math.max(1, NUM_THREADS) : 0;
        } else if (READER_THREADS != null) {
            perFileThreads = 0;
        } else {
            perFileThreads = PerFileWorkers.perFileThreadsOrPool(inputs, NUM_THREADS);
        }
        if (perFileThreads > 0) {
            PerFileWorkers.logThreadAssignment(log, inputs, perFileThreads);
            return new ThreadPlan(perFileThreads, 0, 0);
        }

        final int readerThreads;
        final int countingThreads;
        if (READER_THREADS != null) {
            readerThreads = READER_THREADS;
            countingThreads = COUNTING_THREADS;
        } else if (NUM_THREADS <= 3) {
            readerThreads = NUM_THREADS;
            countingThreads = 0;
        } else {
            countingThreads = NUM_THREADS / 4;
            readerThreads = NUM_THREADS - countingThreads;
        }
        if (readerThreads + countingThreads > 1) {
            log.info(String.format("Using the pooled reader for %d input(s): %d reader thread(s) and %d counting thread(s)%s.",
                    inputs, readerThreads, countingThreads, countingThreads == 0 ? " (the main thread counts)" : ""));
        }
        return new ThreadPlan(0, readerThreads, countingThreads);
    }

    /**
     * @return the barcodes in ALLOWED_BARCODES, or null if there is no allow list.
     * @throws RuntimeException if a barcode is not as long as the BASE_RANGE.
     */
    private Set<String> readAllowedBarcodes(final int totalRangeSize) {
        if (ALLOWED_BARCODES == null) {
            return null;
        }
        final Set<String> allowedBarcodes = FilterBamByTag.readValues(ALLOWED_BARCODES);
        allowedBarcodes.forEach(allowedBarcode -> {
            if (allowedBarcode.length() != totalRangeSize) {
                throw new RuntimeException(String.format("BASE_RANGES implies length of %d, but value '%s' in ALLOWED_BARCODES file %s has length %d",
                        totalRangeSize, allowedBarcode, ALLOWED_BARCODES, allowedBarcode.length()));
            }
        });
        return allowedBarcodes;
    }

    /**
     * The counters are plain long arrays, one set per counting thread (a {@link Partial}), summed at the end.
     * With an allow list, the barcodes go in a table, built once here and then never changed, that gives each one the
     * position of its count: the table is only read while counting, so any number of threads can share it.
     * @param allowedBarcodes if not null, every one of these barcodes has a count, so that a single lookup both
     *                        checks the allow list and finds the counter.
     */
    private BarcodeCounts createCounts(final Set<String> allowedBarcodes, final int barcodeLength) {
        if (allowedBarcodes == null) {
            return new BarcodeCounts(null, 0, barcodeLength);
        }
        final PackedBarcodeMap<Integer> index = new PackedBarcodeMap<>(allowedBarcodes.size());
        int i = 0;
        for (final String bc : allowedBarcodes) {
            index.put(bc, i++);
        }
        return new BarcodeCounts(index, allowedBarcodes.size(), barcodeLength);
    }

    private void writeMetrics(final List<Partial> partials, final BarcodeCounts counts) {
        final MetricsFile<CountBarcodeSequenceMetrics, String> metricsFile = getMetricsFile();
        final Histogram<String> histogram = new Histogram<>("SEQUENCE", "COUNT");
        final CountBarcodeSequenceMetrics metrics = new CountBarcodeSequenceMetrics();
        partials.forEach(partial -> add(metrics, partial.metrics));
        // Allowed barcodes that were never observed (and have no pseudocount) are not emitted, as before.
        final long pseudocount = ALLOWLIST_PSEUDOCOUNT > 0 ? 1 : 0;
        counts.forEach(partials, pseudocount, (bc, count) -> {
            if (count > 0) {
                histogram.increment(bc, count);
            }
        });
        metricsFile.addMetric(metrics);
        metricsFile.addHistogram(histogram);
        final Writer metricsWriter = IOUtil.openFileForBufferedWriting(OUTPUT); // Enables gzip writing
        metricsFile.write(metricsWriter);
        try {
            metricsWriter.close();
        } catch (IOException e) {
            throw new RuntimeIOException(e);
        }
    }

    /**
     * Pull the records from the iterator on this thread, and count them on several threads.  Records go to the
     * counting threads in batches through a small queue, so a record is only ever used by one thread at a time.  The
     * order of the records does not matter for counting.
     */
    private List<Partial> countInParallel(final Iterator<SAMRecord> it, final int countingThreads,
                                                        final List<BaseRange> baseRanges,
                                                        final BarcodeCounts counts) {
        // 1. Set up the counting threads.  Each one takes batches from the queue until it gets the end marker, and
        // returns the metrics of the batches it counted.  The queue is small, so the reader cannot get far ahead of
        // the counters.
        final BlockingQueue<List<SAMRecord>> queue = new ArrayBlockingQueue<>(2 * countingThreads);
        // Compared by identity: tells a counting thread that there are no more batches.
        final List<SAMRecord> end = new ArrayList<>();
        // The first failure of a counting thread.  The others then skip their batches, so the queue keeps draining
        // and this thread is never left waiting on a full queue.
        final AtomicReference<RuntimeException> failure = new AtomicReference<>();
        final ExecutorService executor = Executors.newFixedThreadPool(countingThreads, r -> {
            final Thread t = new Thread(r, "CountBarcodeSequences-counter");
            t.setDaemon(true);
            return t;
        });
        final List<Future<Partial>> futures = new ArrayList<>(countingThreads);
        for (int i = 0; i < countingThreads; i++) {
            futures.add(executor.submit(() -> {
                final Partial partial = counts.newPartial();
                for (List<SAMRecord> batch = take(queue); batch != end; batch = take(queue)) {
                    if (failure.get() != null) {
                        continue;
                    }
                    try {
                        countRecords(batch.iterator(), baseRanges, counts, partial);
                    } catch (RuntimeException e) {
                        failure.compareAndSet(null, e);
                    }
                }
                return partial;
            }));
        }
        // 2. Feed the counting threads: this thread pulls records from the reader in batches and puts them on the
        // queue, which blocks while the queue is full.  Then it sends one end marker per counting thread.
        final Iterator<List<SAMRecord>> batches = Iterators.partition(it, BATCH_SIZE);
        while (failure.get() == null && batches.hasNext()) {
            put(queue, batches.next());
        }
        for (int i = 0; i < countingThreads; i++) {
            put(queue, end);
        }
        // 3. Wait for the counting threads to finish, and merge their metrics.  The counts themselves are already
        // merged, because all the threads add to the same map.
        final List<Partial> partials = new ArrayList<>(countingThreads);
        for (final Future<Partial> future : futures) {
            try {
                partials.add(future.get());
            } catch (InterruptedException | ExecutionException e) {
                throw new RuntimeException(e);
            }
        }
        executor.shutdown();
        if (failure.get() != null) {
            throw failure.get();
        }
        return partials;
    }

    private static List<SAMRecord> take(final BlockingQueue<List<SAMRecord>> queue) {
        try {
            return queue.take();
        } catch (InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    private static void put(final BlockingQueue<List<SAMRecord>> queue, final List<SAMRecord> batch) {
        try {
            queue.put(batch);
        } catch (InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    private static void add(final CountBarcodeSequenceMetrics total, final CountBarcodeSequenceMetrics other) {
        total.NUM_READ_PAIRS += other.NUM_READ_PAIRS;
        total.NUM_NOT_ALLOWED += other.NUM_NOT_ALLOWED;
    }

    /** Count the barcodes of the reads of one iterator, which is read to the end, into the partial. */
    private void countRecords(final Iterator<SAMRecord> it, final List<BaseRange> baseRanges,
                              final BarcodeCounts counts, final Partial partial) {
        final CountBarcodeSequenceMetrics metrics = partial.metrics;
        while (it.hasNext()) {
            final SAMRecord rec = it.next();
            if (!rec.getReadPairedFlag()) {
                throw new RuntimeException("Unexpected unpaired read: " + rec);
            }
            if ((rec.getFirstOfPairFlag() && (BARCODED_READ == 2)) || (rec.getSecondOfPairFlag() && (BARCODED_READ == 1))) {
                continue;
            }
            ++metrics.NUM_READ_PAIRS;
            if (!counts.count(partial, baseRanges, rec.getReadBases())) {
                ++metrics.NUM_NOT_ALLOWED;
            }
        }
    }

    /** The counts of one thread, and the metrics of the reads it counted. */
    private static final class Partial {
        /** With an allow list, the count of each allowed barcode, by the position given by the barcode table. */
        private final long[] counts;
        /** Without one, the count of each barcode seen. */
        private final Map<String, long[]> open;
        private final CountBarcodeSequenceMetrics metrics = new CountBarcodeSequenceMetrics();

        private Partial(final long[] counts, final Map<String, long[]> open) {
            this.counts = counts;
            this.open = open;
        }
    }

    /**
     * What is shared by all counting threads, which only read it: with an allow list, the table that gives each allowed
     * barcode the position of its count in a {@link Partial}.  The barcodes are packed into longs 2 bits per base and
     * looked up straight from the read bases without making a String.  Without an allow list, there is no table, and
     * every distinct barcode seen is added to the map of the partial.
     */
    private static final class BarcodeCounts {
        private final PackedBarcodeMap<Integer> index;
        private final int numAllowed;
        private final int barcodeLength;

        private BarcodeCounts(final PackedBarcodeMap<Integer> index, final int numAllowed, final int barcodeLength) {
            this.index = index;
            this.numAllowed = numAllowed;
            this.barcodeLength = barcodeLength;
        }

        Partial newPartial() {
            return index != null ? new Partial(new long[numAllowed], null) : new Partial(null, new HashMap<>());
        }

        /** Count the barcode of the read in the partial.  @return false if there is an allow list and the barcode is not on it. */
        boolean count(final Partial partial, final List<BaseRange> baseRanges, final byte[] readBases) {
            if (index == null) {
                partial.open.computeIfAbsent(BaseRange.getSequenceForBaseRange(baseRanges, readBases), k -> new long[1])[0]++;
                return true;
            }
            final long key = PackedBarcodeSet.packRead(baseRanges, readBases);
            final Integer position = key != PackedBarcodeSet.NOT_PACKABLE
                    ? index.get(key, barcodeLength)
                    : index.get(BaseRange.getSequenceForBaseRange(baseRanges, readBases));
            if (position == null) {
                return false;
            }
            partial.counts[position]++;
            return true;
        }

        /** Calls the consumer with each barcode and its count summed over the partials, plus the pseudocount for each allowed barcode. */
        void forEach(final List<Partial> partials, final long pseudocount, final BiConsumer<String, Long> consumer) {
            if (index != null) {
                index.forEach((barcode, position) -> {
                    long sum = pseudocount;
                    for (final Partial partial : partials) {
                        sum += partial.counts[position];
                    }
                    consumer.accept(barcode, sum);
                });
            } else {
                final Map<String, Long> total = new HashMap<>();
                partials.forEach(partial -> partial.open.forEach((barcode, count) -> total.merge(barcode, count[0], Long::sum)));
                total.forEach(consumer);
            }
        }
    }

    public static class CountBarcodeSequenceMetrics extends MetricBase {
        public long NUM_READ_PAIRS;
        public long NUM_NOT_ALLOWED;
    }
}
