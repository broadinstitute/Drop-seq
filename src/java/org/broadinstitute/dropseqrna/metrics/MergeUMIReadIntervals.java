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
package org.broadinstitute.dropseqrna.metrics;

import com.google.common.collect.Iterators;
import htsjdk.samtools.util.CloserUtil;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.Log;
import htsjdk.samtools.util.ProgressLogger;
import htsjdk.samtools.util.RuntimeIOException;
import htsjdk.samtools.util.StringUtil;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.barclay.argparser.Hidden;
import org.broadinstitute.dropseqrna.cmdline.CustomCommandLineValidationHelper;
import org.broadinstitute.dropseqrna.cmdline.DropSeq;
import org.broadinstitute.dropseqrna.utils.io.ParallelBgzfOutputStream;
import org.broadinstitute.dropseqrna.utils.io.BatchedReadAheadIterator;
import picard.cmdline.CommandLineProgram;
import picard.cmdline.StandardOptionDefinitions;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.Iterator;
import java.util.List;
import java.util.PriorityQueue;
import java.util.concurrent.Executor;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.stream.Collectors;

@CommandLineProgramProperties(summary = "Merges output of GatherUMIReadIntervals.  It is assumed that there is no " +
        "cell barcode overlap between files.",
        oneLineSummary = "Merges output of GatherUMIReadIntervals.",
        programGroup = DropSeq.class)
public class MergeUMIReadIntervals
        extends CommandLineProgram {
    private static final Log log = Log.getInstance(MergeUMIReadIntervals.class);


    @Argument(shortName = StandardOptionDefinitions.INPUT_SHORT_NAME, doc = "UMI read intervals files to be merged. " +
            "May be gzipped.",
            minElements = 1)
    public List<File> INPUT;

    @Argument(shortName = StandardOptionDefinitions.OUTPUT_SHORT_NAME, doc="Merged UMI read intervals report.  " +
            "May be gzipped.")
    public File OUTPUT;

    @Argument(shortName = "D", doc="Delete input files after merging.")
    public boolean DELETE_INPUTS = false;

    @Argument(doc = "Number of threads used to read the inputs and to compress the output.  When OUTPUT ends in .gz " +
            "it is written as BGZF blocks, which any gzip reader can read, compressed by the codecs selected with " +
            "USE_JDK_DEFLATER and USE_JDK_INFLATER.  The calling thread, which merges the inputs and hands lines to " +
            "the output, is in addition to these threads.")
    public int NUM_THREADS = 1;

    @Hidden
    @Argument(doc = "Number of threads that read and decode the inputs.  Must be given together with WRITER_THREADS, " +
            "in which case NUM_THREADS is ignored.  0 reads on the calling thread.", optional = true)
    public Integer READER_THREADS;

    @Hidden
    @Argument(doc = "Number of threads that compress the output.  Must be given together with READER_THREADS.",
            optional = true)
    public Integer WRITER_THREADS;

    @Override
    protected String[] customCommandLineValidation() {
        final ArrayList<String> list = new ArrayList<>(1);
        if (NUM_THREADS < 1) {
            list.add("NUM_THREADS must be >= 1");
        }
        if ((READER_THREADS == null) != (WRITER_THREADS == null)) {
            list.add("READER_THREADS and WRITER_THREADS must be given together");
        } else if (READER_THREADS != null && (READER_THREADS < 0 || WRITER_THREADS < 1)) {
            list.add("READER_THREADS must be >= 0 and WRITER_THREADS must be >= 1");
        }
        return CustomCommandLineValidationHelper.makeValue(super.customCommandLineValidation(), list);
    }

    @Override
    protected int doWork() {
        IOUtil.assertFileIsWritable(OUTPUT);
        // Instead of fully parsing the inputs, just pass through each input line, looking only at the cell barcode.
        // This will produce nonsensical results if any of the input columns are not in the same order as
        // GatherUMIReadIntervals.writePerUMIStatsHeader defines.
        // Two readers keep the writers busy; more readers do not help.  With fewer than 4 threads, only compress in parallel.
        final int readerThreads = READER_THREADS != null ? READER_THREADS : (NUM_THREADS >= 4 ? 2 : 0);
        final int writerThreads = WRITER_THREADS != null ? WRITER_THREADS : NUM_THREADS - readerThreads;
        log.info("Using " + readerThreads + " reader threads and " + writerThreads + " writer threads.");
        // With no reader threads, the calling thread does the reading
        final ExecutorService readerPool = readerThreads == 0 ? null : Executors.newFixedThreadPool(readerThreads, r -> {
            final Thread thread = new Thread(r, "MergeUMIReadIntervals-reader");
            thread.setDaemon(true);
            return thread;
        });
        final Executor readExecutor = readerPool == null ? Runnable::run : readerPool;
        final List<Input> inputs = INPUT.stream().map(f -> new Input(f, readExecutor)).collect(Collectors.toList());
        final BufferedWriter out = new BufferedWriter(new OutputStreamWriter(
                ParallelBgzfOutputStream.openFileForWriting(OUTPUT, writerThreads)));
        GatherUMIReadIntervals.writePerUMIStatsHeader(out);
        final ProgressLogger prog = new ProgressLogger(log);
        // The inputs are ordered by cell barcode, so all the rows of a cell are consecutive.  Order the inputs by the
        // cell barcode of their next row, and write all rows of that cell from the first input before reordering.
        final PriorityQueue<Input> queue = new PriorityQueue<>(Comparator.comparing((Input i) -> i.lines.peek().cellBarcode));
        inputs.stream().filter(i -> i.lines.hasNext()).forEach(queue::add);
        try {
            while (!queue.isEmpty()) {
                final Input input = queue.poll();
                final String cellBarcode = input.lines.peek().cellBarcode;
                prog.record(cellBarcode, 0);
                do {
                    out.write(input.lines.next().line);
                    out.newLine();
                } while (input.lines.hasNext() && input.lines.peek().cellBarcode.equals(cellBarcode));
                if (input.lines.hasNext()) {
                    queue.add(input);
                }
            }
            out.close();
        } catch (IOException e) {
            throw new RuntimeIOException(e);
        }
        if (readerPool != null) {
            readerPool.shutdownNow();
        }
        inputs.forEach(Input::close);
        if (DELETE_INPUTS) {
            final List<String> couldNotBeDeleted = INPUT.stream().filter(f -> !f.delete()).map(File::getAbsolutePath).collect(Collectors.toList());
            if (!couldNotBeDeleted.isEmpty()) {
                throw new RuntimeIOException("Unabled to delete files: " + StringUtil.join(", ", couldNotBeDeleted));
            }
        }
        return 0;
    }

    /** An input line, and the cell barcode extracted from it. */
    private static class CellLine {
        private final String cellBarcode;
        private final String line;

        private CellLine(final String cellBarcode, final String line) {
            this.cellBarcode = cellBarcode;
            this.line = line;
        }
    }

    /**
     * An input file.  The position of the cell barcode column is found from the header line.  Lines are read ahead
     * on the executor.  The merge consumes one file at a time, so a deep read-ahead is what keeps the other files'
     * readers busy.
     */
    private static class Input {
        private static final int BATCH_SIZE = 2000;
        private static final int READ_AHEAD_BATCHES = 8;

        private final BufferedReader reader;
        private final BatchedReadAheadIterator<String, CellLine> lines;

        private Input(final File file, final Executor executor) {
            reader = IOUtil.openFileForBufferedReading(file);
            // BufferedReader.lines() reports I/O errors as UncheckedIOException
            final Iterator<String> allLines = reader.lines().iterator();
            if (!allLines.hasNext()) {
                throw new RuntimeIOException("No header found in " + file.getAbsolutePath());
            }
            final int cellBarcodeColumn = Arrays.asList(allLines.next().split("\\t", -1)).indexOf(GatherUMIReadIntervals.UmiReadInterval.CELL_BARCODE_HEADER);
            if (cellBarcodeColumn < 0) {
                throw new RuntimeIOException("No " + GatherUMIReadIntervals.UmiReadInterval.CELL_BARCODE_HEADER +
                        " column in " + file.getAbsolutePath());
            }
            final Iterator<String> dataLines = Iterators.filter(allLines, line -> !line.isEmpty());
            lines = new BatchedReadAheadIterator<>(dataLines, line -> new CellLine(getField(line, cellBarcodeColumn, file), line),
                    executor, BATCH_SIZE, READ_AHEAD_BATCHES);
        }

        private static String getField(final String line, final int column, final File file) {
            int start = 0;
            for (int i = 0; i < column; i++) {
                start = line.indexOf('\t', start) + 1;
                if (start == 0) {
                    throw new RuntimeIOException("Too few columns in line of " + file.getAbsolutePath() + ": " + line);
                }
            }
            final int end = line.indexOf('\t', start);
            return end < 0 ? line.substring(start) : line.substring(start, end);
        }

        private void close() {
            CloserUtil.close(reader);
        }
    }
}
