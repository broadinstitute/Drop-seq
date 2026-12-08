/*
 * MIT License
 *
 * Copyright 2019 Broad Institute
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
package org.broadinstitute.dropseqrna.utils;

import htsjdk.samtools.*;
import htsjdk.samtools.metrics.MetricsFile;
import htsjdk.samtools.util.*;
import org.apache.commons.math3.stat.StatUtils;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.Hidden;
import org.broadinstitute.dropseqrna.TranscriptomeException;
import org.broadinstitute.dropseqrna.cmdline.CustomCommandLineValidationHelper;
import org.broadinstitute.dropseqrna.utils.batchwriter.BatchSinkGroup;
import org.broadinstitute.dropseqrna.utils.io.ErrorCheckingPrintStream;
import org.broadinstitute.dropseqrna.utils.readiterators.SamFileMergeUtil;
import org.broadinstitute.dropseqrna.utils.readiterators.SamHeaderAndIterator;
import picard.cmdline.CommandLineProgram;
import picard.cmdline.StandardOptionDefinitions;
import picard.nio.PicardHtsPath;

import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.io.StringWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 *
 * @author skashin
 *
 */

public abstract class AbstractSplitBamClp extends CommandLineProgram {

    protected static final Log log = Log.getInstance(AbstractSplitBamClp.class);
    protected ProgressLogger progressLogger = new ProgressLogger(log, 10000000);


    @Argument(shortName = StandardOptionDefinitions.INPUT_SHORT_NAME, doc = "The input SAM or BAM files to analyze.  They must all have the same sort order", minElements = 1)
    public List<PicardHtsPath> INPUT;

    @Argument(shortName="N", doc="Number of output files to create", mutex={"TARGET_BAM_SIZE"})
    public Integer NUM_OUTPUTS;

    @Argument(shortName="S", doc="Approximate size of split BAMs to be created. This can be a human-readable number like 500M or 2G", mutex={"NUM_OUTPUTS"})
    public String TARGET_BAM_SIZE;

    @Argument(optional=true, shortName = StandardOptionDefinitions.OUTPUT_SHORT_NAME, doc="Template for output file names.  If OUTPUT_LIST is specified, and OUTPUT is a relative path," +
            " output file paths will be relative to the directory of the OUTPUT_LIST.")
    public File OUTPUT;

    @Argument(optional=true, doc="For each output file, this string in the OUTPUT template will be replaced with an integer.")
    public String OUTPUT_SLUG="__SPLITNUM__";

    @Argument(optional=true, shortName="L", doc="If specified, this file will be created, with NUM_OUTPUTS lines, containing all the output files created.")
    public File OUTPUT_LIST;

    @Argument(optional=true, doc="If specified, this file will be created, containing split BAM files' read count distribution stats.")
    public File REPORT;

    @Argument(optional = true, doc="Write a file with the split index of every cell.  Cannot be used if SPLIT_TAG=null.")
    public File OUTPUT_MANIFEST;

    @Argument(optional=true, shortName="W", doc="Overwrite existing files. Default: fail if any files to be created already exist.")
    public boolean OVERWRITE_EXISTING = false;

    @Argument(optional=true, shortName="D", doc="Delete input BAM(s) after splitting them. Default: do not delete input BAM(s).")
    public boolean DELETE_INPUTS = false;

    @Argument(optional = true, shortName = "DI", doc="Delete BAM indices corresponding to input BAMs.  Default: DELETE_INPUTS setting.")
    public Boolean DELETE_INPUT_INDICES;

    @Argument(doc="Number of threads to use in addition to the calling thread, which reads the merged records and decides " +
            "which output each one goes to.  With 1, the calling thread does all the work, as before.  With more, the threads " +
            "are split between reading and decoding the input BAMs, which helps most when there are several input BAMs, and " +
            "encoding and compressing the output BAMs, which are written in batches of records.  Several output BAMs " +
            "share the writing threads.", minValue = 1)
    public int NUM_THREADS = 1;

    @Hidden
    @Argument(doc = "For tuning: the number of threads that read and decode the input BAMs, at least 1.  Must be given " +
            "together with WRITER_THREADS, and then NUM_THREADS is ignored.  By default NUM_THREADS is split " +
            "between reading and writing.", optional = true)
    public Integer READER_THREADS;

    @Hidden
    @Argument(doc = "For tuning: the number of threads that write the output BAMs, at least 1.  Must be given " +
            "together with READER_THREADS.", optional = true)
    public Integer WRITER_THREADS;

    @Hidden
    @Argument(doc = "For tuning: the number of records the writing threads are given at a time, at least 1.  " +
            "Ignored with a single thread.", optional = true)
    public int WRITER_BATCH_SIZE = BatchSinkGroup.DEFAULT_BATCH_SIZE;

    // The output BAMs, created as they are needed.  Created in doWork, once the header is final.
    private SamWriterGroup writers = null;
    /**
     * History of what cell barcodes go into what writers.  This is updated when a new cell barcode is encountered.
     */
    // The number of distinct cell barcodes is not known in advance.  This is a guess to start from, and the map grows.
    private static final int EXPECTED_CELL_BARCODES = 2_000_000;
    private final PackedBarcodeMap<Integer> cellBarcodeWriterIdxMap = new PackedBarcodeMap<>(EXPECTED_CELL_BARCODES);


    protected SamHeaderAndIterator headerAndIterator;
    // Starts out empty, gets expanded to NUM_OUTPUTS writers
    private final List<File> outputFiles = new ArrayList<>();

    public static final String BAM_EXTENSION = ".bam";
    public static final String BAM_LIST_EXTENSION = ".bam_list";
    public static final String BAM_REPORT_EXTENSION =".split_bam_report";

    @Override
    protected String[] customCommandLineValidation() {
        if (OUTPUT_LIST != null) {
            IOUtil.assertFileIsWritable(OUTPUT_LIST);
        }
        if (OUTPUT_MANIFEST != null) {
            IOUtil.assertFileIsWritable(OUTPUT_MANIFEST);
        }
        if (REPORT != null) {
            IOUtil.assertFileIsWritable(REPORT);
        }
        final List<String> errors = new ArrayList<>();
        if ((READER_THREADS == null) != (WRITER_THREADS == null)) {
            errors.add("READER_THREADS and WRITER_THREADS must be given together.");
        } else if (READER_THREADS != null && (READER_THREADS < 1 || WRITER_THREADS < 1)) {
            errors.add("READER_THREADS and WRITER_THREADS must be at least 1.");
        }
        if (WRITER_BATCH_SIZE < 1) {
            errors.add("WRITER_BATCH_SIZE must be at least 1.");
        }
        return CustomCommandLineValidationHelper.makeValue(super.customCommandLineValidation(), errors);
    }

    /**
     * How many threads read and decode the inputs, and how many write the outputs.  With a single thread, and no
     * READER_THREADS and WRITER_THREADS, there is one reader and no writer threads, and the calling thread writes the
     * outputs itself, as it always did.  READER_THREADS and WRITER_THREADS, if given, are used as they are and
     * NUM_THREADS is ignored.  Otherwise the threads are split about evenly, and the readers get the extra one if
     * there is an odd number.
     * <p>
     * The calling thread does the merging, splitting and handing over to the writers in addition to these threads.
     */
    private ThreadSplit getReaderAndWriterThreads() {
        if (READER_THREADS != null) {
            return new ThreadSplit(READER_THREADS, WRITER_THREADS);
        }
        if (NUM_THREADS == 1) {
            return new ThreadSplit(1, 0);
        }
        final int readers = (NUM_THREADS + 1) / 2;
        return new ThreadSplit(readers, NUM_THREADS - readers);
    }

    private record ThreadSplit(int readerThreads, int writerThreads) {
    }

    protected void writeRecord(final int writerIdx, final SAMRecord rec) {
        writers.write(writerIdx, rec);
    }

    protected int addWriter() {
        if (writers.size() >= NUM_OUTPUTS) {
            throw new IllegalStateException("Should not be requesting another writer.");
        }
        final int writerIdx = writers.size();
        final File samFile = getRelativeSplitBamFile(writerIdx);
        outputFiles.add(samFile);
        writers.addOutput(getActualSplitBamFile(samFile));
        return writerIdx;
    }

    protected void ensureWriter(final int writerIdx) {
        if (writerIdx == writers.size()) {
            addWriter();
        } else if (writerIdx > writers.size()) {
            throw new IllegalStateException("Requesting writer beyond the last one");
        }
        // else nothing to do.
    }

    /**
     * Find the existing writer for the given cell barcode, or create a new writer if we haven't created all of them
     * yet, or pick the existing writer with the fewest reads.
     * @param cellBarcode The barcode to be written.
     * @return index of the output.
     */
    protected int getWriterIdxForCellBarcode(String cellBarcode) {
        Integer writerIdx = cellBarcodeWriterIdxMap.get(cellBarcode);
        if (writerIdx == null) {
            if (writers.size() < NUM_OUTPUTS) {
                writerIdx = addWriter();
            } else {
                // find writer with the fewest reads
                Long minCount = null;
                for (int idx = 0; idx < writers.size(); idx++) {
                    long readCount = writers.getReadCount(idx);
                    if (minCount == null || readCount < minCount) {
                        writerIdx = idx;
                        minCount = readCount;
                    }
                }
            }
            cellBarcodeWriterIdxMap.put(cellBarcode, writerIdx);
        }
        if (writerIdx == null) {
            throw new TranscriptomeException("Failed to get a writer");
        }
        return writerIdx;
    }

    private enum FileSizeSuffix  {
        k(1024L),
        m(1024L * 1024L),
        g(1024L * 1024L * 1024L),
        t(1024L * 1024L * 1024L * 1024L);

        private final long size;

        FileSizeSuffix(long size) {
            this.size = size;
        }

        public long getSize() {
            return size;
        }
    }

    // public so it can be called from unit test
    @Override
    public int doWork() {
        INPUT = FileListParsingUtils.expandPicardHtsPathList(INPUT);
        final List<Path> inputPaths = PicardHtsPath.toPaths(INPUT);

        if (OUTPUT != null && !OUTPUT.getPath().contains(OUTPUT_SLUG)) {
            throw new IllegalArgumentException(OUTPUT + " does not contain the replacement token " + OUTPUT_SLUG);
        }

        if (OUTPUT == null) {
            setDefaultOutput();
        }

        if (DELETE_INPUT_INDICES == null) {
            DELETE_INPUT_INDICES = DELETE_INPUTS;
        }

        // Check that input BAM files can be deleted
        if (DELETE_INPUTS) {
            for (final Path bamFile : inputPaths) {
                IOUtil.assertFileIsWritable(bamFile);
            }
        }

        if (DELETE_INPUT_INDICES) {
            for (final Path bamFile : inputPaths) {
                final Path index = SamFiles.findIndex(bamFile);
                if (index != null && Files.exists(index)) {
                    IOUtil.assertFileIsWritable(index);
                }
            }
        }

        if (TARGET_BAM_SIZE != null) {
            long targetSize = dehumanizeFileSize(TARGET_BAM_SIZE);
            NUM_OUTPUTS = (int) Math.max(1, Math.round(1.0 * getTotalBamSize(inputPaths) / targetSize));
        }

        checkOutputOverwrites();

        final ThreadSplit threads = getReaderAndWriterThreads();
        if (NUM_OUTPUTS == 1 && threads.writerThreads() > 1) {
            log.warn(String.format("There is only one output, which only one writer thread can write at a time, so %d writer " +
                    "threads will not make it faster, and only add CPU use.  Use fewer threads, for example NUM_THREADS 2.",
                    threads.writerThreads()));
        }
        if (threads.writerThreads() > 0) {
            log.info(String.format("Using %d thread(s) to read and decode the inputs, and %d thread(s) to write the outputs " +
                            "in batches of %d records.",
                    threads.readerThreads(), threads.writerThreads(), WRITER_BATCH_SIZE));
        }
        headerAndIterator = SamFileMergeUtil.mergeInputPaths(inputPaths, true, SamReaderFactory.makeDefault(),
                threads.readerThreads());
        SamHeaderUtil.addPgRecord(headerAndIterator.header, this);
        writers = threads.writerThreads() == 0
                ? SamWriterGroup.direct(headerAndIterator.header, CREATE_INDEX)
                : SamWriterGroup.batched(headerAndIterator.header, CREATE_INDEX, threads.writerThreads(), WRITER_BATCH_SIZE);
        splitBAMs();
        CloserUtil.close(headerAndIterator.iterator);
        writers.close();
        if (OUTPUT_MANIFEST != null) {
            writeManifest(OUTPUT_MANIFEST);
        }


        writeOutputList();
        writeReport();

        if (DELETE_INPUTS) {
            deleteInputBamFiles();
        }


        return 0;
    }

    private void setDefaultOutput() {
        if (INPUT.size() > 1) {
            throw new IllegalArgumentException("OUTPUT must be specified when INPUT list contains more than one BAM file");
        }

        final File bamFile = INPUT.getFirst().toPath().toFile();
        if (!bamFile.getName().endsWith(BAM_EXTENSION)) {
            throw new IllegalArgumentException("Input BAM file " + bamFile.getAbsolutePath() + " does not have the extension " + BAM_EXTENSION);
        }

        String bamRootName = bamFile.getName().replaceAll("\\" + BAM_EXTENSION + "$", "");
        OUTPUT = new File(bamFile.getParent(), bamRootName + "." + OUTPUT_SLUG + BAM_EXTENSION);
    }

    private File getRelativeSplitBamFile(int splitIdx) {
        final String outputPath = OUTPUT.toString().replace(OUTPUT_SLUG, String.valueOf(splitIdx));
        return new File(outputPath);
    }

    private File getActualSplitBamFile(File samFile) {
        final File actualFileToOpen;
        if (OUTPUT_LIST == null) {
            actualFileToOpen = samFile;
        } else {
            actualFileToOpen = FileListParsingUtils.resolveFilePath(OUTPUT_LIST.getAbsoluteFile().getParentFile(), samFile);
        }

        return actualFileToOpen;
    }

    private void checkOutputOverwrites() {
        for (int splitIdx=0; splitIdx<NUM_OUTPUTS; splitIdx++) {
            final File splitBamFile = getActualSplitBamFile(getRelativeSplitBamFile(splitIdx));
            if (splitBamFile.exists()) {
                // Check that this output BAM is not one of the INPUT BAMs
                for (final Path inputBam : PicardHtsPath.toPaths(INPUT)) {
                    if (splitBamFile.toPath().toAbsolutePath().equals(inputBam.toAbsolutePath())) {
                        throw new IllegalArgumentException("Output BAM file " + splitBamFile.getAbsolutePath() +
                                " is the same as input BAM " + FileUtils.toAbsoluteString(inputBam));
                    }
                }

                if (OVERWRITE_EXISTING) {
                    log.warn("BAM file " + splitBamFile.getAbsolutePath() + " exists and will be overwritten");
                } else {
                    throw new IllegalArgumentException("BAM file " + splitBamFile.getAbsolutePath() + " already exists, but OVERWRITE_EXISTING is set to false.");
                }
            } else {
                IOUtil.assertFileIsWritable(splitBamFile);
            }
        }
    }

    /**
     * Split inputs in whatever manner is appropriate
     */
    protected abstract void splitBAMs();

    /**
     * Writes the manifest, one {@link CellBarcodeSplitBamMetric} row per cell barcode.  There can be hundreds of millions
     * of barcodes, so this does not build a metric object per barcode ({@link MetricsFile#addMetric} keeps them all
     * until the file is written).  {@link MetricsFile} writes the file around one placeholder row; the real rows are
     * decoded from the barcode map one at a time and written where the placeholder was.
     *
     * While it doesn't feel good to 
     */
    protected void writeManifest(final File manifest) {
        final MetricsFile<CellBarcodeSplitBamMetric, Integer> metricsFile = getMetricsFile();
        final boolean empty = cellBarcodeWriterIdxMap.size() == 0;
        if (!empty) {
            metricsFile.addMetric(new CellBarcodeSplitBamMetric(MANIFEST_PLACEHOLDER, 0, outputFiles.getFirst()));
        }
        final StringWriter template = new StringWriter();
        metricsFile.write(template);
        final String text = template.toString();
        try (final BufferedWriter writer = IOUtil.openFileForBufferedWriting(manifest)) {
            if (empty) {
                writer.write(text);
                return;
            }
            final String placeholderRow = manifestRow(MANIFEST_PLACEHOLDER, 0);
            final int start = text.indexOf(placeholderRow);
            if (start < 0 || text.indexOf(placeholderRow, start + 1) >= 0) {
                throw new IllegalStateException("Manifest row format does not match MetricsFile:\n" + text);
            }
            writer.write(text, 0, start);
            cellBarcodeWriterIdxMap.forEach((cellBarcode, fileIndex) -> {
                try {
                    writer.write(manifestRow(cellBarcode, fileIndex));
                } catch (IOException e) {
                    throw new RuntimeIOException("Exception writing " + manifest.getAbsolutePath(), e);
                }
            });
            final int end = start + placeholderRow.length();
            writer.write(text, end, text.length() - end);
        } catch (IOException e) {
            throw new RuntimeIOException("Exception writing " + manifest.getAbsolutePath(), e);
        }
    }

    // Not a valid barcode, so it cannot be confused with a real row.
    private static final String MANIFEST_PLACEHOLDER = "#placeholder#";

    /** One manifest line, formatted as {@link MetricsFile} formats a {@link CellBarcodeSplitBamMetric}. */
    private String manifestRow(final String cellBarcode, final int fileIndex) {
        return manifestFormat.format(cellBarcode) + MetricsFile.SEPARATOR + manifestFormat.format(fileIndex) +
                MetricsFile.SEPARATOR + manifestFormat.format(outputFiles.get(fileIndex)) + System.lineSeparator();
    }

    private final FormatUtil manifestFormat = new FormatUtil();

    private String getOutputNameRoot() {
        String outputName = OUTPUT.getName().replaceAll("\\" + BAM_EXTENSION + "$", "");

        String outputNameRoot;
        int index = outputName.indexOf(OUTPUT_SLUG);
        if (index < 0) {
            outputNameRoot = outputName;
        } else if (index == 0) {
            outputNameRoot = "split";
        } else {
            outputNameRoot = outputName.substring(0, index);
        }
        outputNameRoot = outputNameRoot.replaceAll("\\.+$", "");

        return outputNameRoot;
    }

    private void writeOutputList() {
        final File listFile = (OUTPUT_LIST == null)
            ? new File(OUTPUT.getParent(), getOutputNameRoot() + BAM_LIST_EXTENSION)
            : OUTPUT_LIST;
        final PrintStream out = new ErrorCheckingPrintStream(IOUtil.openFileForWriting(listFile));

        for (File outputFile : outputFiles) {
            out.println(outputFile.toString());
        }

        out.close();
    }


    private void writeReport() {
        final MetricsFile<SplitBamSummaryMetric, Integer> metricsFile = new MetricsFile<>();

        Histogram<Integer> readCountHistogram = new Histogram<>("SPLIT_INDEX", "READ_COUNT");
        final double[] readCounts = new double[writers.size()];
        for (int idx=0; idx<writers.size(); idx++) {
            readCounts[idx] = writers.getReadCount(idx);
            readCountHistogram.increment(idx, readCounts[idx]);
        }
        metricsFile.addMetric(new SplitBamSummaryMetric(StrictMath.round(StatUtils.mean(readCounts)), StrictMath.round(StatUtils.variance(readCounts))));
        metricsFile.addHistogram(readCountHistogram);
        final File reportFile = (REPORT == null)
                ? new File(OUTPUT.getParent(), getOutputNameRoot() + BAM_REPORT_EXTENSION)
                : REPORT;
        metricsFile.write(reportFile);
    }

    private void maybeDeleteIndex(final Path bam) {
        if (DELETE_INPUT_INDICES) {
            final Path index = SamFiles.findIndex(bam);
            if (index != null && index.toFile().exists()) {
                try {
                    Files.delete(index);
                } catch (IOException e) {
                    log.error("Index file " + index.toAbsolutePath() + " could not be deleted.");
                }
            }
        }
    }

    private void maybeDeleteBamFile(final Path bam) {
        maybeDeleteIndex(bam);
        if (DELETE_INPUTS) {
            try {
                Files.delete(bam);
            } catch (IOException e) {
                if (Files.isSymbolicLink(bam)) {
                    // Delete symlink, but don't fail if there is a problem
                    log.error(e, "Symbolic link " + bam.toAbsolutePath() + " could not be deleted");
                } else {
                    throw new RuntimeException("Error deleting " + bam, e);
                }
            }
        }
    }

    private void deleteInputBamFiles() {
        for (Path bamPath : PicardHtsPath.toPaths(INPUT)) {
            try {
                while (Files.isSymbolicLink(bamPath)) {
                    Path symlinkPath = bamPath;
                    bamPath = Files.readSymbolicLink(bamPath);
                    maybeDeleteBamFile(symlinkPath);
                }
/*              If input file is in the current directory and does not have a parent, this results in NPE.
                I can't figure out the context in which the code below makes sense, but leaving it here in
                case I'm missing something.
                if (!bamPath.isAbsolute()) {
                    bamPath = bamFile.toPath().getParent().resolve(bamPath);
                }
*/

                maybeDeleteBamFile(bamPath);
            } catch (IOException ex) {
                throw new RuntimeException("Error deleting " + bamPath, ex);
            }
        }
    }

    private long dehumanizeFileSize(String fileSizeString) {
        long conversionFactor = 1;

        char suffix = fileSizeString.charAt(fileSizeString.length() - 1);
        if (Character.isAlphabetic(suffix)) {
            try {
                conversionFactor = FileSizeSuffix.valueOf(String.valueOf(suffix).toLowerCase()).getSize();
                fileSizeString = fileSizeString.substring(0, fileSizeString.length() -1);
            } catch (IllegalArgumentException ex) {
                throw new IllegalArgumentException("Error: " + suffix + " is not a valid file size suffix");
            }
        }

        double size;
        try {
            size = Double.parseDouble(fileSizeString);
        } catch (NumberFormatException ex) {
            throw new IllegalArgumentException("Error: " + fileSizeString + " is not a valid number");
        }

        return (long) (conversionFactor * size);
    }

    private long getTotalBamSize(List<Path> inputList) {
        long size = 0;
        try {
            for (final Path path : inputList) {
                size += Files.size(path);
            }
        } catch (IOException ex) {
            throw new RuntimeException("Error computing the total BAM file size", ex);
        }

        return size;
    }
}
