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
package org.broadinstitute.dropseqrna.barnyard.digitalallelecounts;

import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.testng.Assert;
import org.testng.annotations.Test;

import htsjdk.samtools.util.Interval;

public class SNPUMICellReadIteratorWrapperTest {

	/**
	 * The SNP with the best mean GQ wins; on equal GQ, the one with the most reads; on equal reads too, the lowest position.
	 * The answer must not depend on the order of the map.
	 */
	@Test
	public void testChooseSnp() {
		final Interval low = new Interval("chr1", 100, 100);
		final Interval mid = new Interval("chr1", 200, 200);
		final Interval high = new Interval("chr1", 300, 300);
		final Map<Interval, Double> gq = new HashMap<>();
		gq.put(low, 40d);
		gq.put(mid, 40d);
		gq.put(high, 40d);

		// all tied on GQ and reads: lowest position.
		assertChosen(low, gq, high, 1, mid, 1, low, 1);
		// tied on GQ: most reads.
		assertChosen(mid, gq, high, 1, mid, 2, low, 1);
		// best GQ beats more reads.
		gq.put(high, 41d);
		assertChosen(high, gq, high, 1, mid, 2, low, 1);
	}

	/** Checks the choice for the SNPs and read counts given as (snp, reads) pairs, inserted in both orders. */
	private void assertChosen(final Interval expected, final Map<Interval, Double> gq, final Object... snpsAndReads) {
		final Map<Interval, List<Integer>> forward = new LinkedHashMap<>();
		final Map<Interval, List<Integer>> reverse = new LinkedHashMap<>();
		for (int i = 0; i < snpsAndReads.length; i += 2)
			forward.put((Interval) snpsAndReads[i], Collections.nCopies((Integer) snpsAndReads[i + 1], 0));
		final List<Interval> keys = Arrays.asList(forward.keySet().toArray(new Interval[0]));
		Collections.reverse(keys);
		for (final Interval k : keys) reverse.put(k, forward.get(k));
		Assert.assertEquals(SNPUMICellReadIteratorWrapper.chooseSnp(forward, gq), expected);
		Assert.assertEquals(SNPUMICellReadIteratorWrapper.chooseSnp(reverse, gq), expected);
	}
}
