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
package org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.sampleassignment.multisample;

import java.util.Arrays;
import java.util.List;

import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.LikelihoodUtils;
import org.testng.Assert;
import org.testng.annotations.Test;

import htsjdk.samtools.util.Interval;
import htsjdk.variant.variantcontext.GenotypeType;

public class VariantDataTest {

	@Test
	public void testImpossibleOne () {
		char [] bases = {'A', 'A', 'T', 'T', 'T'};
		int [] qualities = {10,10,10,10,10};
		VariantData vd = new VariantData(new Interval("chr1", 1, 1), 'A', 'T', GenotypeType.HOM_REF, GenotypeType.HET, bases, qualities);

		int impossibleOne=vd.getNumImpossibleAllelesGenotypeOne();
		int impossibleTwo=vd.getNumImpossibleAllelesGenotypeTwo();
		Assert.assertEquals(impossibleOne, 3);
		Assert.assertEquals(impossibleTwo, 0);

	}

	@Test(expectedExceptions=IllegalArgumentException.class)
	// test a no-call SNP state with no missing data.
	public void testMissingDataWithException() {
		char [] bases = {'A', 'A', 'A', 'A', 'T'};
		int [] qualities = {10,10,10,10,10};
		VariantData vd = new VariantData(new Interval("chr1", 1, 1), 'A', 'T', GenotypeType.HOM_REF, GenotypeType.NO_CALL, bases, qualities, null, null, null, null);
		@SuppressWarnings("unused")
		double one = vd.getLogLikelihood(1);
	}

	@Test
	public void testMissingData1() {
		char [] bases = {'A', 'A', 'A', 'A', 'T'};
		int [] qualities = {10,10,10,10,10};
		double missingDataLikelihood =0.6;
		VariantData vd = new VariantData(new Interval("chr1", 1, 1), 'A', 'T', GenotypeType.HOM_REF, GenotypeType.NO_CALL, bases, qualities, missingDataLikelihood, null, null, null);
		// this should be sum(log10(c(0.9, 0.9,0.9,0.9,0.1)))=-1.18303
		double one = vd.getLogLikelihood(1);
		Assert.assertEquals(one, -1.18303, 0.01);
		// this should be sum(log10(c(0.6,0.6,0.6,0.6,0.6)))=-1.109244
		double zero = vd.getLogLikelihood(0);
		Assert.assertEquals(zero, -1.109244, 0.01);
	}

	@Test
	public void testImpossibleTwo () {
		char [] bases = {'A', 'A', 'T', 'T', 'T'};
		int [] qualities = {10,10,10,10, 10};
		VariantData vd = new VariantData(new Interval("chr1", 1, 1), 'A', 'T', GenotypeType.HOM_VAR, GenotypeType.HET, bases, qualities);

		int impossibleOne=vd.getNumImpossibleAllelesGenotypeOne();
		int impossibleTwo=vd.getNumImpossibleAllelesGenotypeTwo();
		Assert.assertEquals(impossibleOne, 2);
		Assert.assertEquals(impossibleTwo, 0);

	}

	@Test
	// The flat likelihood loop must give exactly the same bits as the library's mixed model over the per-UMI likelihoods.
	public void testLogLikelihoodIsTheLibraryMixedModel () {
		final char [] bases = {'A', 'A', 'T', 'T', 'T', 'A', 'C', 'T', 'A', 'T', 'T'};
		final int [] qualities = {10, 37, 20, 30, 12, 40, 33, 8, 25, 31, 2};
		final double maf = 0.3;
		final double contamination = 0.05;
		for (final GenotypeType [] g : new GenotypeType [] [] {{GenotypeType.HOM_REF, GenotypeType.HET}, {GenotypeType.HOM_VAR, GenotypeType.HOM_REF}, {GenotypeType.HET, GenotypeType.NO_CALL}}) {
			final VariantData vd = new VariantData(new Interval("chr1", 1, 1), 'A', 'T', g[0], g[1], bases, qualities, 0.1, 0.5, contamination, maf);
			final double [] [] likes = new double [bases.length] [];
			for (int i=0; i<bases.length; i++)
				likes[i] = LikelihoodUtils.getInstance().getLikelihoodManyObservations((byte) 'A', (byte) 'T', Arrays.asList(g[0], g[1]), (byte) bases[i], (byte) qualities[i],
						0.1, null, 0.5, maf, contamination);
			for (final double mixture : new double [] {0, 1, 0.5, 0.8, 0.1, 1e-5, 0.123456789, 1/3d, 0.999999}) {
				final List<Double> mixtures = Arrays.asList(mixture, 1-mixture);
				final double expected = LikelihoodUtils.getInstance().getLogLikelihoodMixedModel(likes, mixtures);
				Assert.assertEquals(Double.doubleToLongBits(vd.getLogLikelihood(mixture)), Double.doubleToLongBits(expected), "mixture " + mixture);
			}
		}
	}
}
