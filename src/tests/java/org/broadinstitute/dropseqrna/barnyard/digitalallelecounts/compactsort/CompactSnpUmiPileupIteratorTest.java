/*
 * MIT License
 *
 * Copyright 2026 Broad Institute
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
package org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.compactsort;

import java.io.File;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.broadinstitute.dropseqrna.barnyard.ParseBarcodeFile;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SNPUMIBasePileup;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SNPUMICellReadIteratorWrapper;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SortOrder;
import org.broadinstitute.dropseqrna.utils.readiterators.MissingTagFilteringIterator;
import org.testng.Assert;
import org.testng.annotations.Test;

import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalList;

public class CompactSnpUmiPileupIteratorTest {
	private static final String DIR = "testdata/org/broadinstitute/dropseq/barnyard/digitalallelecounts/";
	private static final File BAM = new File(DIR + "smallTest_snpUMIPileUp.retagged.bam");
	private static final File CELLS = new File(DIR + "hek_cells_cell_barcodes.txt");
	private static final File SNPS = new File(DIR + "hek_cells_2snps.intervals");

	/**
	 * With an in-memory limit of 2 records, both sorts write their reads to many files on disk and merge them back, so the
	 * spill codec is used for every read.  The pileups must be the same as when everything stays in memory.  The reads are
	 * not filtered to those that overlap a SNP, so reads with no SNP are written too, and an extra SNP next to an existing one
	 * gives reads with more than one SNP.
	 */
	@Test
	public void testSpillToDisk() {
		final List<String> inMemory = pileups(CompactSnpUmiPileupIterator.MAX_RECORDS_IN_RAM);
		Assert.assertFalse(inMemory.isEmpty());
		Assert.assertEquals(pileups(2), inMemory);
	}

	private List<String> pileups(final int maxRecordsInRam) {
		final IntervalList snpIntervals = IntervalList.fromFile(SNPS);
		snpIntervals.add(new Interval("HUMAN_1", 76227021, 76227021, false, "extra"));
		final Map<Interval, Double> tiedGQ = new HashMap<>();
		for (final Interval i : snpIntervals) tiedGQ.put(i, 30d);
		final List<String> result = new ArrayList<>();
		final SamReader reader = SamReaderFactory.makeDefault().open(BAM);
		final CompactSnpUmiPileupIterator iter = new CompactSnpUmiPileupIterator(
				new MissingTagFilteringIterator(reader.iterator(), "gn", "XC", "XM"),
				SNPUMICellReadIteratorWrapper.createOverlapDetector(snpIntervals), snpIntervals.getHeader().getSequenceDictionary(),
				"XC", "gn", "XM", "XF", ParseBarcodeFile.readCellBarcodeFile(CELLS), tiedGQ, SortOrder.SNP_CELL, -1, null,
				maxRecordsInRam, true);
		while (iter.hasNext()) {
			final SNPUMIBasePileup p = iter.next();
			result.add(p.getSNPInterval() + "|" + p.getGene() + "|" + p.getCell() + "|" + p.getMolecularBarcode() + "|"
					+ p.getBasesAsCharacters() + "|" + p.getQualities() + "|" + p.getLocusFunctions());
		}
		iter.close();
		return result;
	}
}
