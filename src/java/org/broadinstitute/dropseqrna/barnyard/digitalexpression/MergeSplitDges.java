/*
 * MIT License
 *
 * Copyright 2024 Broad Institute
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
package org.broadinstitute.dropseqrna.barnyard.digitalexpression;

import htsjdk.samtools.util.*;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.dropseqrna.barnyard.DigitalExpression;
import org.broadinstitute.dropseqrna.cmdline.DropSeq;
import org.broadinstitute.dropseqrna.cmdline.CustomCommandLineValidationHelper;
import org.broadinstitute.dropseqrna.utils.FileListParsingUtils;
import org.broadinstitute.dropseqrna.utils.io.ParallelBgzfOutputStream;
import picard.cmdline.CommandLineProgram;
import picard.cmdline.StandardOptionDefinitions;
import picard.util.TabbedInputParser;

import java.io.*;
import java.util.*;
import java.util.stream.IntStream;

@CommandLineProgramProperties(
        summary = "Merges multiple tabular dense Digital Gene Expression files into a single dense tabular file.  " +
                "It is assumed that the cell barcodes in the inputs are non-overlapping, and that genes are in " +
                "alphabetic order.  Cells are written in cell barcode order, so the output " +
                "does not depend on how cells were divided among the inputs or on the order of the inputs.",
        oneLineSummary = "Merges multiple tabular dense Digital Gene Expression files into a single dense tabular file.",
        programGroup = DropSeq.class
)
public class MergeSplitDges
extends CommandLineProgram {
    private final Log log = Log.getInstance(MergeSplitDges.class);

    // Reused to assemble each output line, see writeLine()
    private final StringBuilder row = new StringBuilder();
    private char[] rowChars = new char[0];

    @Argument(shortName = StandardOptionDefinitions.INPUT_SHORT_NAME, doc = "The DGE files to merge. These must be " +
            "dense, tabular DGEs with gene rows in alphabetic order.")
    public List<File> INPUT;

    @Argument(doc = "The Prefix to add to every cell barcode so that cell barcodes seen "
            + "in multiple DGEs can be differentiated.  A typical setting would be 'EXP1_', yielding barcodes like EXP1_ACTGACCGTTTG.  " +
            "If this is used, it must be invoked as many times as INPUT.  This is option is typically not necessary " +
            "for split DGEs.", optional = true)
    public List<String> PREFIX;
    @Argument(shortName = StandardOptionDefinitions.OUTPUT_SHORT_NAME, doc="The output dense, tabular DGE file.  " +
            "If filename ends with .gz, will be compressed.")
    public File OUTPUT;

    @Argument(doc = "If a gene is not present for an input DGE, use this value for all cell barcodes in that DGE.")
    public String MISSING_VALUE = "0";

    @Argument(shortName = "H", doc="If true, write a header in the DGE file")
    public boolean OUTPUT_HEADER=true;

    @Argument(doc="How strict to be when merging DGE headers. It is expected that split DGEs will contain the same library, " +
            "thus the default is not to complain.")
    public DgeHeaderMerger.Stringency HEADER_STRINGENCY = DgeHeaderMerger.Stringency.NONE;

    @Argument(doc = "The number of threads that compress the output when OUTPUT ends in .gz, at least 1.  With 1 the " +
            "calling thread compresses.  The output is written as BGZF blocks, which any gzip reader can read, " +
            "compressed by the codec selected with USE_JDK_DEFLATER: set it to true to compress with libdeflate, " +
            "which is much faster than JDK zlib.", minValue = 1)
    public int NUM_THREADS = 1;

    @Override
    protected String[] customCommandLineValidation() {
        final List<String> errors = new ArrayList<>(1);
        if (NUM_THREADS < 1) {
            errors.add("NUM_THREADS must be at least 1, not " + NUM_THREADS);
        }
        return CustomCommandLineValidationHelper.makeValue(super.customCommandLineValidation(), errors);
    }

    @Override
    protected int doWork() {
        INPUT = FileListParsingUtils.expandFileList(INPUT);
        for (final File f: INPUT)
            IOUtil.assertFileIsReadable(f);
        IOUtil.assertFileIsWritable(OUTPUT);
        if (INPUT.isEmpty()) {
            log.error("No input files specified.");
            return 1;
        }
        if (PREFIX == null) {
            PREFIX = new ArrayList<>();
        }
        if (!PREFIX.isEmpty() && INPUT.size()!=PREFIX.size()) {
            log.error("Must have the same number of INPUT and PREFIX parameters, or else no PREFIXes can be specified");
            return 1;
        }
        BufferedWriter out = new BufferedWriter(new OutputStreamWriter(ParallelBgzfOutputStream.openFileForWriting(OUTPUT, NUM_THREADS)));
        if (OUTPUT_HEADER) {
            final DgeHeader mergedHeader = DgeHeaderMerger.mergeDgeHeaders(INPUT, Collections.EMPTY_LIST, HEADER_STRINGENCY);
            mergedHeader.addCommand(getCommandLine());
            new DgeHeaderCodec().encode(out, mergedHeader);
        }
        final DgeReader[] readers = openInputs();
        // Cell barcodes in input order, and for each output column the input-order index of the cell written there.
        final String[] inputOrderBarcodes = Arrays.stream(readers).flatMap(r -> Arrays.stream(r.cellBarcodes)).toArray(String[]::new);
        final int numCellBarcodes = inputOrderBarcodes.length;
        final int[] outputToInput = sortedOrder(inputOrderBarcodes);

        // Write header row
        writeLine(out, DigitalExpression.GENE_COLUMN, inputOrderBarcodes, outputToInput);

        // One gene's values, one String per cell, held in input order.  They are kept as separate fields and are
        // never joined into a single line String: writeLine() writes them one at a time in output order, via outputToInput.
        final String[] inputOrderValues = new String[numCellBarcodes];
        // Write gene rows
        String nextGene;
        while ((nextGene = getNextGene(readers)) != null) {
            int i = 0;
            for (final DgeReader reader: readers) {
                if (nextGene.equals(reader.nextGene())) {
                    // current gene is present in this DGE so copy its expression values
                    System.arraycopy(reader.nextRow(), 1, inputOrderValues, i, reader.numCellBarcodes);
                } else {
                    // current gene is not present in this DGE so use missing values
                    System.arraycopy(reader.getMissingValues(), 0, inputOrderValues, i, reader.numCellBarcodes);
                }
                i += reader.numCellBarcodes;
            }
            writeLine(out, nextGene, inputOrderValues, outputToInput);
        }
        try {
            out.close();
        } catch (IOException e) {
            throw new RuntimeIOException(e);
        }
        CloserUtil.close(readers);
        return 0;
    }

    /**
     * @return the indices of the (unique) values, in the order that visits the values in ascending order.
     */
    private static int[] sortedOrder(final String[] values) {
        return IntStream.range(0, values.length).boxed().sorted(Comparator.comparing(k -> values[k]))
                .mapToInt(Integer::intValue).toArray();
    }

    /**
     * Write one line: the first field, then the values in the order given by outputToInput.  The line is assembled in
     * a reusable buffer and written with one call, because writing each field to the writer takes its lock twice per
     * field, which was the main cost of this program once the fields stopped being joined into a String.
     */
    private void writeLine(final BufferedWriter out, final String first, final String[] values, final int[] outputToInput) {
        row.setLength(0);
        row.append(first);
        for (final int k : outputToInput) {
            row.append('\t').append(values[k]);
        }
        row.append(System.lineSeparator());
        final int length = row.length();
        if (rowChars.length < length) {
            rowChars = new char[Math.max(length, rowChars.length * 2)];
        }
        row.getChars(0, length, rowChars, 0);
        try {
            out.write(rowChars, 0, length);
        } catch (final IOException e) {
            throw new RuntimeIOException("Error writing row: " + first, e);
        }
    }

    /**
     * Open the inputs files and check that there are no duplicate cell barcodes.
     */
    private DgeReader[] openInputs() {
        final DgeReader[] readers = new DgeReader[INPUT.size()];
        final Set<String> cellBarcodes = new HashSet<>();
        for (int i = 0; i < INPUT.size(); ++i) {
            final String prefix = (PREFIX.isEmpty()? null: PREFIX.get(i));
            readers[i] = new DgeReader(INPUT.get(i), prefix);
            for (final String cellBarcode : readers[i].cellBarcodes) {
                if (cellBarcodes.contains(cellBarcode)) {
                    throw new IllegalArgumentException(cellBarcode + " appears in " + INPUT.get(i) +
                            " and some previous input file.");
                }
                cellBarcodes.add(cellBarcode);
            }
        }
        return readers;
    }

    /**
     * Get the next gene in alphabetic order from the readers.
     * @param readers
     * @return the alphabetically earliest gene from the next gene of each input, or null if all inputs are exhausted.
     */
    private String getNextGene(final DgeReader[] readers) {
        String nextGene = null;
        for (final DgeReader reader: readers) {
            final String thisGene = reader.nextGene();
            if (nextGene == null) {
                nextGene = thisGene;
            } else if (thisGene != null && thisGene.compareTo(nextGene) < 0) {
                nextGene = thisGene;
            }
        }
        return nextGene;
    }

    private class DgeReader
    implements Closeable {
        final File file;
        final TabbedInputParser parser;
        private final PeekableIterator<String[]> iterator;
        final String[] cellBarcodes;
        final int numCellBarcodes;
        private String[] missingValues = null;
        private String _nextGene;

        public DgeReader(final File file, final String prefix) {
            this.file = file;
            parser = new TabbedInputParser(false, file);
            iterator = new PeekableIterator<>(parser.iterator());
            final String[] headerRow = iterator.next();
            if (!DigitalExpression.GENE_COLUMN.equals(headerRow[0])) {
                throw new IllegalArgumentException("Header row of " + file + " should start with '" +
                        DigitalExpression.GENE_COLUMN + "', but instead starts with '" + headerRow[0] + "'.");
            }
            numCellBarcodes = headerRow.length - 1;
            cellBarcodes = Arrays.copyOfRange(headerRow, 1, headerRow.length);
            if (prefix != null) {
                for (int i = 0; i < cellBarcodes.length; ++i) {
                    cellBarcodes[i] = prefix + cellBarcodes[i];
                }
            }
            _nextGene = iterator.hasNext()? iterator.peek()[0]: null;
        }

        String nextGene() {
            return _nextGene;
        }

        String[] nextRow() {
            final String[] ret = iterator.next();
            final String peekGene = iterator.hasNext()? iterator.peek()[0]: null;
            if (peekGene != null && _nextGene != null) {
                if (peekGene.compareTo(_nextGene) <= 0) {
                    throw new IllegalArgumentException(String.format("Genes are not in alphabetic order(%s <= %s) in %s",
                            peekGene, _nextGene, file));
                }
            }
            _nextGene = peekGene;
            return ret;
        }

        String[] getMissingValues() {
            if (missingValues == null) {
                missingValues = new String[numCellBarcodes];
                Arrays.fill(missingValues, MISSING_VALUE);
            }
            return missingValues;
        }

        @Override
        public void close() {
            parser.close();
        }
    }
}
