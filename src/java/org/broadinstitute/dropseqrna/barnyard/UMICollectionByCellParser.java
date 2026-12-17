package org.broadinstitute.dropseqrna.barnyard;

import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.IterableOnceIterator;
import htsjdk.samtools.util.Log;
import htsjdk.samtools.util.ProgressLogger;
import org.broadinstitute.dropseqrna.barnyard.digitalexpression.UMICollection;
import org.broadinstitute.dropseqrna.utils.io.ReadAheadTextFile;
import org.broadinstitute.dropseqrna.utils.io.TabDelimitedColumns;

import java.io.File;
import java.text.NumberFormat;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import java.util.concurrent.Executor;
import java.util.function.Function;

/**
 * Given a molecular barcodes file
 * (tab-separated compressed text file with header: CELL_BARCODE, GENE, MOLECULAR_BARCODE,  NUM_OBS)
 * Will yield a list of UMICollection objects (One per cell+gene pair) for each cell.
 * @author dmeyer
 */
public class UMICollectionByCellParser extends IterableOnceIterator<List<UMICollection>> {

    private static final String CELL = GatherMolecularBarcodeDistributionByGene.CELL_BARCODE_COLUMN;
    private static final String GENE = GatherMolecularBarcodeDistributionByGene.GENE_COLUMN;
    private static final String MOLECULAR_BARCODE = GatherMolecularBarcodeDistributionByGene.MOLECULAR_BARCODE_COLUMN;
    private static final String NUM_OBS = GatherMolecularBarcodeDistributionByGene.NUM_OBS_COLUMN;

    private final ReadAheadTextFile<Row> rows;
    private final Log log = Log.getInstance(UMICollectionByCellParser.class);
    private final ProgressLogger progress;

    /** The next row to be used: not skipped, and in order.  Null at the end of the file. */
    private Row nextRow;
    /** The last row read, skipped or not, to check the order of the file. */
    private Row previousRow;

    /**
     * Constructor to parse a given molecular barcode file.
     * @param input molecular barcode file object (ends in .molBC.txt.gz)
     */
    public UMICollectionByCellParser(File input, boolean skipChimeric) {
        this(input, skipChimeric, null);
    }

    /**
     * Constructor to parse a given molecular barcode file, keeping only some of the cell barcodes.
     * Reads and splits the lines on the calling thread.
     * @param input molecular barcode file object (ends in .molBC.txt.gz)
     * @param cellBarcodes the cell barcodes to keep; rows of any other cell barcode are skipped, and progress is logged
     *                     as a fraction of this list.  If null, all cell barcodes are kept.
     */
    public UMICollectionByCellParser(File input, boolean skipChimeric, Set<String> cellBarcodes) {
        this(input, skipChimeric, cellBarcodes, Runnable::run);
    }

    /**
     * Constructor to parse a given molecular barcode file, keeping only some of the cell barcodes.
     * @param input molecular barcode file object (ends in .molBC.txt.gz)
     * @param cellBarcodes the cell barcodes to keep; rows of any other cell barcode are skipped, and progress is logged
     *                     as a fraction of this list.  If null, all cell barcodes are kept.
     * @param readExecutor runs the reading, decompressing and splitting of the lines ahead of the consumer.
     *                     {@code Runnable::run} does it all on the calling thread.
     */
    public UMICollectionByCellParser(File input, boolean skipChimeric, Set<String> cellBarcodes, Executor readExecutor) {
        this.progress = cellBarcodes == null
                ? new CellProgressLogger(log, 10000, "cell barcodes")
                : new CellProgressLogger(log, 1000, "of " + NumberFormat.getIntegerInstance().format(cellBarcodes.size()) + " cell barcodes");
        IOUtil.assertFileIsReadable(input);
        rows = new ReadAheadTextFile<>(input, header -> rowConverter(header, input, skipChimeric, cellBarcodes), readExecutor);
        advance();
    }

    public UMICollectionByCellParser(File input) {
        this(input, false);
    }

    /** One line of the file.  Only the cell barcode and gene are set for a row that is skipped. */
    private static final class Row {
        final String cell;
        final String gene;
        final String molecularBarcode;
        final int numObs;
        final boolean skip;

        Row(final String cell, final String gene, final String molecularBarcode, final int numObs, final boolean skip) {
            this.cell = cell;
            this.gene = gene;
            this.molecularBarcode = molecularBarcode;
            this.numObs = numObs;
            this.skip = skip;
        }
    }

    /** @return the function that splits a line, for a file with this header */
    private static Function<String, Row> rowConverter(final String header, final File input, final boolean skipChimeric,
                                                      final Set<String> cellBarcodes) {
        final TabDelimitedColumns columns = skipChimeric
                ? new TabDelimitedColumns(header, input, CELL, GENE, MOLECULAR_BARCODE, NUM_OBS, "CHIMERIC")
                : new TabDelimitedColumns(header, input, CELL, GENE, MOLECULAR_BARCODE, NUM_OBS);
        return line -> {
            final TabDelimitedColumns.Fields fields = columns.split(line);
            final String cell = fields.get(0);
            final String gene = fields.get(1);
            if ((cellBarcodes != null && !cellBarcodes.contains(cell)) || (skipChimeric && fields.get(4).equals("true"))) {
                return new Row(cell, gene, null, 0, true);
            }
            return new Row(cell, gene, fields.get(2), Integer.parseInt(fields.get(3)), false);
        };
    }

    /** Moves to the next row that is not skipped, checking that the file is ordered by cell barcode then gene. */
    private void advance() {
        nextRow = null;
        while (rows.hasNext()) {
            final Row row = rows.next();
            if (previousRow != null) {
                final int order = previousRow.cell.compareTo(row.cell);
                if (order > 0 || (order == 0 && previousRow.gene.compareTo(row.gene) > 0)) {
                    throw new IllegalStateException("Underlying iterator is not in asserted order!");
                }
            }
            previousRow = row;
            if (!row.skip) {
                nextRow = row;
                return;
            }
        }
    }

    @Override
    public boolean hasNext() { return nextRow != null; }

    @Override
    public List<UMICollection> next() {
        ArrayList<UMICollection> res = new ArrayList<>();

        Row row = nextRow;
        advance();
        UMICollection currentUMI = new UMICollection(row.cell, row.gene);
        currentUMI.incrementMolecularBarcodeCount(row.molecularBarcode, row.numObs);

        //when a new gene/cell is seen, make a new object and put records into that, and store the old gene/cell.
        while (nextRow != null) {
            row = nextRow;
            if (!row.cell.equals(currentUMI.getCellBarcode())) {
                res.add(currentUMI);
                progress.record("",0);
                return res;
            }
            if (!row.gene.equals(currentUMI.getGeneName())) {
                res.add(currentUMI);
                currentUMI = new UMICollection(row.cell, row.gene);
            }
            currentUMI.incrementMolecularBarcodeCount(row.molecularBarcode, row.numObs);
            advance();
        }
        res.add(currentUMI);
        progress.record("",0);
        return res;
    }

    @Override
    public void close() {
        rows.close();
    }

    /**
     * Logs progress every 10,000 cells.  ProgressLogger was written for records with a genomic position and ends its message
     * with "Last read position: chrom:pos", which is meaningless here (there is no position in a text report), so that is left off.
     */
    private static class CellProgressLogger extends ProgressLogger {
        private final Log log;

        CellProgressLogger(final Log log, final int interval, final String noun) {
            super(log, interval, "Processed", noun);
            this.log = log;
        }

        @Override
        protected void log(final String... message) {
            log.info(String.join("", message).replaceFirst("\\s*Last read position:.*$", ""));
        }
    }
}

