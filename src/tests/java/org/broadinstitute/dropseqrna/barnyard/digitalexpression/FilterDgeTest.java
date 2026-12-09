/*
 * MIT License
 *
 * Copyright 2017 Broad Institute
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

import htsjdk.samtools.metrics.MetricsFile;
import org.broadinstitute.dropseqrna.barnyard.DigitalExpression;
import org.broadinstitute.dropseqrna.barnyard.DigitalExpressionTestUtil;
import org.broadinstitute.dropseqrna.utils.io.ErrorCheckingPrintWriter;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

public class FilterDgeTest {

	// cells CAATCCGACAAC	CACTAAAGCCAG	TCCCTTCAAGTA	ATGGTCTCAAAC	CCTTCCATGCGA
	// genes Arl6ip1 Prkg1 Rasa1 Exosc2 Gimap5 Ranbp6 Tet3 Nmnat3

	/*
	private final File exampleOne = new File("testdata/org/broadinstitute/dropseq/private/barnyard/digitalexpression/dge_example1.txt.gz");
	private final File retainCells=new File("testdata/org/broadinstitute/dropseq/private/barnyard/digitalexpression/retainCells.txt");
	private final File removeCells=new File("testdata/org/broadinstitute/dropseq/private/barnyard/digitalexpression/removeCells.txt");
	private final File retainGenes=new File("testdata/org/broadinstitute/dropseq/private/barnyard/digitalexpression/retainGenes.txt");
	private final File removeGenes=new File("testdata/org/broadinstitute/dropseq/private/barnyard/digitalexpression/removeGenes.txt");
	 */



    private static final String[] CELLS_TO_RETAIN = {"ATCAGGGACAGA", "TTGCCTTACGCG", "TACAATTAAGGC"};

	@Test(dataProvider = "testFilteringWithHeadersDataProvider")
	public void testFilteringWithHeaders(final boolean inputHasHeader, final boolean outputHasHeader) throws IOException {
		final File inDge = DigitalExpressionTestUtil.makeDigitalExpressionFile(inputHasHeader);
        final File outDge = File.createTempFile("testFilteringWithHeaders.", DigitalExpressionTestUtil.DIGITAL_EXPRESSION_EXTENSION);
        outDge.deleteOnExit();
        final File cellsFile = makeCellsToRetainFile();
        final FilterDge fd = new FilterDge();
        fd.INPUT = inDge;
        fd.OUTPUT = outDge;
        fd.OUTPUT_HEADER = outputHasHeader;
        fd.CELLS_RETAIN = cellsFile;
        Assert.assertEquals(fd.doWork(), 0);
	}

    private File makeCellsToRetainFile() throws IOException {
        final File cellsFile = File.createTempFile("testFilteringWithHeaders.", ".cells.list");
        cellsFile.deleteOnExit();
        final PrintWriter writer = new ErrorCheckingPrintWriter(cellsFile);
        for (final String cell : CELLS_TO_RETAIN)
			writer.println(cell);
        writer.close();
        return cellsFile;
    }

    @DataProvider(name = "testFilteringWithHeadersDataProvider")
    public Object[][] testFilteringWithHeadersDataProvider() {
        return new Object[][]{
                {false, false},
                {false, true},
                {true, false},
                {true, true}
        };
    }

    @Test(dataProvider = "testFilteringWithSummaryDataProvider")
    public void testFilteringWithSummary(final boolean useInputSummary) throws IOException {
	    final boolean inputHasHeader = false;
        final File inDge = DigitalExpressionTestUtil.makeDigitalExpressionFile(inputHasHeader);
        final File inDgeSummary = DigitalExpressionTestUtil.makeSummaryPathFromDgePath(inDge);
        final File outDge = File.createTempFile("testFilteringWithSummary.", DigitalExpressionTestUtil.DIGITAL_EXPRESSION_EXTENSION);
        outDge.deleteOnExit();
        final File cellsFile = makeCellsToRetainFile();
        final FilterDge fd = new FilterDge();
        fd.INPUT = inDge;
        fd.OUTPUT = outDge;
        fd.OUTPUT_HEADER = false;
        fd.CELLS_RETAIN = cellsFile;
        fd.INPUT_SUMMARY = useInputSummary? inDgeSummary: null;
        fd.OUTPUT_SUMMARY = File.createTempFile("testFilteringWithSummary.", DigitalExpressionTestUtil.DIGITAL_EXPRESSION_SUMMARY_EXTENSION);
        fd.OUTPUT_SUMMARY.deleteOnExit();
        Assert.assertEquals(fd.doWork(), 0);
        List<DigitalExpression.DESummary> summaries = MetricsFile.readBeans(fd.OUTPUT_SUMMARY);
        Assert.assertEquals(CELLS_TO_RETAIN.length, summaries.size());
        final Set<String> cellsToRetain = new HashSet<>(Arrays.asList(CELLS_TO_RETAIN));
        for (final DigitalExpression.DESummary summary : summaries) {
            Assert.assertTrue(cellsToRetain.contains(summary.CELL_BARCODE));
        }
    }

    @DataProvider(name = "testFilteringWithSummaryDataProvider")
    public Object[][] testFilteringWithSummaryDataProvider() {
	    return new Object[][] {
                {true},
                {false}
        };
    }

    /**
     * Hand-written DGE.  g2 is all zero in the retained cells, g3 only has values in an excluded cell, and g6 has
     * zeros that are not the literal "0".
     */
    private static final String[] SMALL_DGE = {
            "GENE\tc1\tc2\tc3\tc4",
            "g1\t0\t2\t0\t1",
            "g2\t0\t0\t0\t0",
            "g3\t3\t0\t0\t0",
            "g4\t1\t1\t5\t0",
            "g5\t0\t0\t0\t7",
            "g6\t0.0\t0.0\t0.0\t0.0"};

    private List<String> runSmallFilter(final String[] cellsRetain, final String[] genesRetain, final String[] genesRemove,
                                         final File outputSummary) throws IOException {
        final File inDge = File.createTempFile("testFilteringSmall.in.", ".txt");
        inDge.deleteOnExit();
        Files.write(inDge.toPath(), Arrays.asList(SMALL_DGE));
        final File outDge = File.createTempFile("testFilteringSmall.out.", ".txt");
        outDge.deleteOnExit();
        final FilterDge fd = new FilterDge();
        fd.INPUT = inDge;
        fd.OUTPUT = outDge;
        fd.OUTPUT_HEADER = false;
        fd.CELLS_RETAIN = makeListFile(cellsRetain);
        fd.GENES_RETAIN = genesRetain == null ? null : makeListFile(genesRetain);
        fd.GENES_REMOVE = genesRemove == null ? null : makeListFile(genesRemove);
        fd.OUTPUT_SUMMARY = outputSummary;
        Assert.assertEquals(fd.doWork(), 0);
        return Files.readAllLines(outDge.toPath());
    }

    private File makeListFile(final String[] values) throws IOException {
        final File f = File.createTempFile("testFilteringSmall.", ".list");
        f.deleteOnExit();
        Files.write(f.toPath(), Arrays.asList(values));
        return f;
    }

    @Test
    public void testFilteringCellsAndGenes() throws IOException {
        final File summaryFile = File.createTempFile("testFilteringSmall.", DigitalExpressionTestUtil.DIGITAL_EXPRESSION_SUMMARY_EXTENSION);
        summaryFile.deleteOnExit();
        // Cells come out in input order, not retain-file order; genes with nothing > 0 in the retained cells are dropped.
        final String[] cells = {"c4", "c2"};
        Assert.assertEquals(runSmallFilter(cells, null, null, summaryFile),
                Arrays.asList("GENE\tc2\tc4", "g1\t2\t1", "g4\t1\t0", "g5\t0\t7"));
        final Map<String, DigitalExpression.DESummary> summaries = new HashMap<>();
        final List<DigitalExpression.DESummary> beans = MetricsFile.readBeans(summaryFile);
        for (final DigitalExpression.DESummary summary : beans)
            summaries.put(summary.CELL_BARCODE, summary);
        Assert.assertEquals(summaries.size(), 2);
        Assert.assertEquals(summaries.get("c2").NUM_GENES, 2);
        Assert.assertEquals(summaries.get("c2").NUM_TRANSCRIPTS, 3);
        Assert.assertEquals(summaries.get("c4").NUM_GENES, 2);
        Assert.assertEquals(summaries.get("c4").NUM_TRANSCRIPTS, 8);

        Assert.assertEquals(runSmallFilter(cells, null, new String[]{"g4"}, null),
                Arrays.asList("GENE\tc2\tc4", "g1\t2\t1", "g5\t0\t7"));
        // GENES_RETAIN wins over GENES_REMOVE, and genes outside a non-empty GENES_RETAIN are removed.
        Assert.assertEquals(runSmallFilter(cells, new String[]{"g4", "g5"}, new String[]{"g4"}, null),
                Arrays.asList("GENE\tc2\tc4", "g4\t1\t0", "g5\t0\t7"));
    }

    @Test
    public void testFilteringNoCellsRetained() throws IOException {
        Assert.assertTrue(runSmallFilter(new String[0], null, null, null).isEmpty());
    }
}
