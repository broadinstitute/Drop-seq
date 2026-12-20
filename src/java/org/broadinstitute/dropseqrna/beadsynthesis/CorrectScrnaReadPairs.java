/*
 * MIT License
 *
 * Copyright 2025 Broad Institute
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

import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SamFiles;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.util.*;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.Hidden;
import org.broadinstitute.dropseqrna.utils.io.ParallelBamWriter;
import org.broadinstitute.barclay.argparser.ArgumentCollection;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.dropseqrna.cmdline.CustomCommandLineValidationHelper;
import org.broadinstitute.dropseqrna.cmdline.DropSeq;
import org.broadinstitute.dropseqrna.utils.AbstractSplitBamClp;
import org.broadinstitute.dropseqrna.utils.FileListParsingUtils;
import org.broadinstitute.dropseqrna.utils.PairedSamRecordIterator;
import org.broadinstitute.dropseqrna.utils.SamHeaderUtil;
import org.broadinstitute.dropseqrna.utils.readiterators.SamFileMergeUtil;
import org.broadinstitute.dropseqrna.utils.readiterators.SamHeaderAndIterator;
import org.broadinstitute.dropseqrna.utils.readiterators.parallel.ReadMode;
import org.broadinstitute.dropseqrna.utils.readpairs.ReadPair;
import picard.cmdline.CommandLineProgram;
import picard.cmdline.StandardOptionDefinitions;
import picard.nio.PicardHtsPath;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

@CommandLineProgramProperties(
        summary = "Correct edit-distance 1 errors in cell barcodes in scRNA-seq read pairs, in which a region of " +
                "one read of the pair contains the raw cell barcode.  The corrected cell barcode is assigned to the " +
                "read in a tag.  The reads are not altered beyond the addition of tags.",
        oneLineSummary = "Correct edit-distance 1 errors in cell barcodes in scRNA-seq read pairs.",
        programGroup = DropSeq.class
)
public class CorrectScrnaReadPairs
extends CommandLineProgram {

    protected static final Log log = Log.getInstance(CorrectScrnaReadPairs.class);
    protected ProgressLogger progressLogger = new ProgressLogger(log, 10000000);


    @Argument(shortName = StandardOptionDefinitions.INPUT_SHORT_NAME, doc = "The input paired-end SAM or BAM files to " +
            "correct.  They must all have the same sort order", minElements = 1)
    public List<PicardHtsPath> INPUT;

    @Argument(shortName = StandardOptionDefinitions.OUTPUT_SHORT_NAME,
            doc="Output SAM or BAM, tagged with corrected cell barcodes.")
    public File OUTPUT;

    @Argument(optional=true, shortName="D", doc="Delete input BAM(s) after splitting them. Default: do not delete input BAM(s).")
    public boolean DELETE_INPUTS = false;

    @Argument(optional = true, shortName = "DI", doc="Delete BAM indices corresponding to input BAMs.  Default: DELETE_INPUTS setting.")
    public Boolean DELETE_INPUT_INDICES;

    @Argument(optional = true, doc = "Number of threads to use.  With 1, everything is done on the calling thread.  " +
            "With more than 1, the output is written on a separate thread, and the other NUM_THREADS - 1 threads are " +
            "used for reading the input.")
    public int NUM_THREADS = 1;

    @ArgumentCollection
    public CorrectScrnaReadPairsArgumentCollection ARGUMENT_COLLECTION = new CorrectScrnaReadPairsArgumentCollection();

    @Override
    protected String[] customCommandLineValidation() {
        final List<String> errors = new ArrayList<>();
        if (NUM_THREADS < 1) {
            errors.add("NUM_THREADS must be at least 1.");
        }
        if (WRITER_THREADS < 1) {
            errors.add("WRITER_THREADS must be at least 1.");
        }
        return CustomCommandLineValidationHelper.makeValue(super.customCommandLineValidation(), errors);
    }

    @Hidden
    @Argument(doc = "Number of threads that encode and compress the output BAM.  1 keeps the htsjdk writer.  More than 1 uses ParallelBamWriter: the same records and header, but different compressed block boundaries, and no index or MD5 file (the htsjdk writer is used, with a warning, if one is requested).")
    public int WRITER_THREADS = 1;

    @Hidden
    @Argument(optional = true, doc = "How the input is read, see ReadMode.  AUTO reads a single unaligned input with htsjdk async IO.  For tuning.")
    public ReadMode READ_MODE = ReadMode.AUTO;

    @Hidden
    @Argument(optional = true, doc = "Number of threads that decode input records when READ_MODE uses a decode pool.  Default: NUM_THREADS - 1.  For tuning.")
    public Integer READER_THREADS;

    @Override
    protected int doWork() {
        INPUT = FileListParsingUtils.expandPicardHtsPathList(INPUT);
        final List<Path> inputPaths = PicardHtsPath.toPaths(INPUT);
        inputPaths.stream().forEach(p -> IOUtil.assertFileIsReadable(p));
        IOUtil.assertFileIsWritable(OUTPUT);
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
        final SamHeaderAndIterator  headerAndIterator = SamFileMergeUtil.mergeInputPaths(inputPaths, true,
                SamReaderFactory.makeDefault(),
                READER_THREADS != null ? READER_THREADS : Math.max(1, NUM_THREADS - 1), READ_MODE);
        final SAMFileWriter samFileWriter = WRITER_THREADS > 1
                ? ParallelBamWriter.open(headerAndIterator.header, true, OUTPUT, WRITER_THREADS,
                        IOUtil.getCompressionLevel(), CREATE_INDEX, false)
                : new SAMFileWriterFactory().setCreateIndex(CREATE_INDEX).
                setUseAsyncIo(NUM_THREADS > 1).
                makeSAMOrBAMWriter(headerAndIterator.header, true, OUTPUT);
        // ParallelBamWriter.open returns the htsjdk writer (synchronous) when an index or MD5 file was requested.
        log.info("Writing output: ", samFileWriter instanceof ParallelBamWriter
                ? "ParallelBamWriter, " + WRITER_THREADS + " encode/compress threads"
                : NUM_THREADS > 1 && WRITER_THREADS == 1 ? "htsjdk async IO, separate writer thread"
                : "htsjdk writer, synchronous IO, calling thread");

        SamHeaderUtil.addPgRecord(headerAndIterator.header, this);
        final BarcodeCorrector barcodeCorrector = new BarcodeCorrector(ARGUMENT_COLLECTION);
        barcodeCorrector.setVERBOSITY(VERBOSITY);
        final PairedSamRecordIterator iterator = new PairedSamRecordIterator(headerAndIterator.iterator);
        for (ReadPair pair: new IterableAdapter<>(iterator)) {
            progressLogger.record(pair.getFirstRead());
            barcodeCorrector.correctReadPair(pair);
            samFileWriter.addAlignment(pair.getFirstRead());
            samFileWriter.addAlignment(pair.getSecondRead());
        }
        CloserUtil.close(headerAndIterator.iterator);
        samFileWriter.close();
        if (ARGUMENT_COLLECTION.METRICS != null) {
            barcodeCorrector.writeMetrics(ARGUMENT_COLLECTION.METRICS, getMetricsFile());
        }

        try {
            if (DELETE_INPUTS) {
                inputPaths.stream().forEach(p -> {
                    try {
                        Files.delete(p);
                    } catch (IOException e) {
                        throw new RuntimeIOException(e);
                    }
                });
            }
            if (DELETE_INPUT_INDICES) {
                for (final Path inputBam : inputPaths) {
                    final Path index = SamFiles.findIndex(inputBam);
                    if (index != null && index.toFile().exists()) {
                        Files.delete(index);

                    }
                }
            }
        } catch (IOException e) {
            throw new RuntimeIOException(e);
        }

        return 0;
    }
    /** Stock main method, for testing. */
    public static void main(final String[] args) {
        System.exit(new CorrectScrnaReadPairs().instanceMain(args));
    }
}
