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
import org.broadinstitute.dropseqrna.utils.io.ReadAheadTextFile;
import org.broadinstitute.dropseqrna.utils.io.ReaderThreads;
import org.broadinstitute.dropseqrna.utils.io.RunMergingIterator;
import org.broadinstitute.dropseqrna.utils.io.TabDelimitedLine;
import picard.cmdline.CommandLineProgram;
import picard.cmdline.StandardOptionDefinitions;

import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.concurrent.Executor;
import java.util.function.Function;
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
        final ReaderThreads readExecutor = new ReaderThreads(readerThreads, "MergeUMIReadIntervals-reader");
        // The position of the cell barcode column is found from each file's header line
        final List<ReadAheadTextFile<CellLine>> inputs = INPUT.stream().map(file -> new ReadAheadTextFile<>(file, header -> {
            final int cellBarcodeColumn = TabDelimitedLine.columnIndex(header, GatherUMIReadIntervals.UmiReadInterval.CELL_BARCODE_HEADER, file);
            return line -> new CellLine(TabDelimitedLine.field(line, cellBarcodeColumn), line);
        }, readExecutor)).collect(Collectors.toList());
        final BufferedWriter out = new BufferedWriter(new OutputStreamWriter(
                ParallelBgzfOutputStream.openFileForWriting(OUTPUT, writerThreads)));
        GatherUMIReadIntervals.writePerUMIStatsHeader(out);
        final ProgressLogger prog = new ProgressLogger(log);
        // The inputs are ordered by cell barcode, so all the rows of a cell are consecutive.  Merge by cell barcode:
        // all rows of a cell are written from one input before the next, in input order if a cell is in several.
        final RunMergingIterator<CellLine> merged = new RunMergingIterator<>(inputs, Comparator.comparing((CellLine line) -> line.cellBarcode));
        try {
            String previousCellBarcode = null;
            while (merged.hasNext()) {
                final CellLine line = merged.next();
                if (!line.cellBarcode.equals(previousCellBarcode)) {
                    prog.record(line.cellBarcode, 0);
                    previousCellBarcode = line.cellBarcode;
                }
                out.write(line.line);
                out.newLine();
            }
            out.close();
        } catch (IOException e) {
            throw new RuntimeIOException(e);
        }
        readExecutor.close();
        merged.close();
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
}
