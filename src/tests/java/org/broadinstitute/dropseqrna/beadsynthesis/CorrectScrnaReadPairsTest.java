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

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import org.broadinstitute.dropseqrna.utils.TestUtils;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import picard.nio.PicardHtsPath;

import java.util.Collections;

public class CorrectScrnaReadPairsTest {
    @Test(dataProvider = "testBasicDataProvider")
    public void testBasic(boolean tagBothReads, int numThreads) {
        CorrectScrnaReadPairs clp = new CorrectScrnaReadPairs();
        clp.INPUT = Collections.singletonList(new PicardHtsPath(CorrectAndSplitScrnaReadPairsTest.INPUT_SAM));
        clp.ARGUMENT_COLLECTION.ALLOWED_BARCODE_COUNTS = CorrectAndSplitScrnaReadPairsTest.EXPECTED_BARCODES_HIST;
        clp.ARGUMENT_COLLECTION.BARCODED_READ = 1;
        clp.ARGUMENT_COLLECTION.BASE_RANGE = CorrectAndSplitScrnaReadPairsTest.BASE_RANGE;
        clp.ARGUMENT_COLLECTION.METRICS = TestUtils.getTempReportFile("test.", ".corrected_barcode_metrics");
        clp.OUTPUT = TestUtils.getTempReportFile("CorrectScrnaReadPairsTest.", ".sam");
        clp.ARGUMENT_COLLECTION.TAG_BOTH_READS = tagBothReads;
        clp.NUM_THREADS = numThreads;
        Assert.assertEquals(clp.doWork(), 0);
        final SamReader reader = SamReaderFactory.makeDefault().open(clp.OUTPUT);
        for (final SAMRecord rec : reader) {
            if (rec.getSecondOfPairFlag() || tagBothReads) {
                final String cellBarcode = rec.getStringAttribute(clp.ARGUMENT_COLLECTION.BARCODE_TAG);
                final String expectedCellBarcode = rec.getReadName().split(":")[1];
                Assert.assertEquals(cellBarcode, expectedCellBarcode, rec.getSAMString());
            }
        }
    }

    @DataProvider(name = "testBasicDataProvider")
    public Object[][] testBasicDataProvider() {
        return new Object[][]{
                {false, 1},
                {true, 1},
                {false, 2},
                {true, 4}
        };
    }

    @Test
    public void testInvalidNumThreads() {
        final CorrectScrnaReadPairs clp = new CorrectScrnaReadPairs();
        clp.NUM_THREADS = 0;
        final String[] errors = clp.customCommandLineValidation();
        Assert.assertNotNull(errors);
        Assert.assertEquals(errors.length, 1);
    }

    /** ParallelBamWriter (WRITER_THREADS > 1) must write the same records as the htsjdk writer. */
    @Test
    public void testWriterThreadsGiveSameOutput() {
        final java.io.File[] outputs = new java.io.File[2];
        final int[] writerThreads = {1, 4};
        for (int i = 0; i < 2; i++) {
            final CorrectScrnaReadPairs clp = new CorrectScrnaReadPairs();
            clp.INPUT = Collections.singletonList(new PicardHtsPath(CorrectAndSplitScrnaReadPairsTest.INPUT_SAM));
            clp.ARGUMENT_COLLECTION.ALLOWED_BARCODE_COUNTS = CorrectAndSplitScrnaReadPairsTest.EXPECTED_BARCODES_HIST;
            clp.ARGUMENT_COLLECTION.BARCODED_READ = 1;
            clp.ARGUMENT_COLLECTION.BASE_RANGE = CorrectAndSplitScrnaReadPairsTest.BASE_RANGE;
            clp.ARGUMENT_COLLECTION.METRICS = TestUtils.getTempReportFile("test.", ".corrected_barcode_metrics");
            clp.OUTPUT = TestUtils.getTempReportFile("CorrectScrnaReadPairsTest.", ".bam");
            clp.WRITER_THREADS = writerThreads[i];
            Assert.assertEquals(clp.doWork(), 0);
            outputs[i] = clp.OUTPUT;
        }
        TestUtils.assertSamFilesSame(outputs[1], outputs[0], false);
    }

    @Test
    public void testInvalidWriterThreads() {
        final CorrectScrnaReadPairs clp = new CorrectScrnaReadPairs();
        clp.WRITER_THREADS = 0;
        Assert.assertNotNull(clp.customCommandLineValidation());
    }
}
