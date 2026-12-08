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

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.util.Collections;

import org.testng.Assert;
import org.testng.annotations.Test;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.util.Interval;
import picard.annotation.LocusFunction;

public class SnpUmiReadTest {

	/**
	 * Reads survive the spill file codec, with and without a sequence dictionary: SNPs with and without a name, on either
	 * strand, on a contig the dictionary does not have; a read with no locus function and no SNPs; a read with no base at a SNP.
	 */
	@Test
	public void testCodecRoundTrip() {
		final Interval named = new Interval("chr1", 100, 100, false, "rs1");
		final Interval unnamedMinus = new Interval("chr1", 200, 200, true, null);
		final Interval otherContig = new Interval("chrUn", 300, 300, false, "rs3");
		final SnpUmiRead several = new SnpUmiRead("CELL", "GENE_A,GENE_B", "UMI", LocusFunction.CODING,
				new Interval[] {named, unnamedMinus, otherContig}, new byte[] {'A', 'C', 0}, new byte[] {30, 20, 0});
		final SnpUmiRead none = new SnpUmiRead("CELL", "GENE_A", "UMI2", null, new Interval[0], new byte[0], new byte[0]);
		final SAMSequenceDictionary dict = new SAMSequenceDictionary(Collections.singletonList(new SAMSequenceRecord("chr1", 1000)));

		for (final SAMSequenceDictionary d : new SAMSequenceDictionary[] {dict, null}) {
			final SnpUmiRead.Codec codec = new SnpUmiRead.Codec(d);
			final ByteArrayOutputStream bytes = new ByteArrayOutputStream();
			codec.setOutputStream(bytes);
			codec.encode(several);
			codec.encode(none);
			codec.setInputStream(new ByteArrayInputStream(bytes.toByteArray()));
			assertSame(codec.decode(), several);
			assertSame(codec.decode(), none);
			Assert.assertNull(codec.decode());
		}
	}

	private static void assertSame(final SnpUmiRead actual, final SnpUmiRead expected) {
		Assert.assertEquals(actual.cell, expected.cell);
		Assert.assertEquals(actual.gene, expected.gene);
		Assert.assertEquals(actual.umi, expected.umi);
		Assert.assertEquals(actual.function, expected.function);
		Assert.assertEquals(actual.snps.length, expected.snps.length);
		for (int i = 0; i < expected.snps.length; i++) {
			final Interval a = actual.snps[i];
			final Interval e = expected.snps[i];
			Assert.assertEquals(a.getContig(), e.getContig());
			Assert.assertEquals(a.getStart(), e.getStart());
			Assert.assertEquals(a.getEnd(), e.getEnd());
			Assert.assertEquals(a.isNegativeStrand(), e.isNegativeStrand());
			Assert.assertEquals(a.getName(), e.getName());
			final SnpUmiRead an = actual.narrowTo(a);
			final SnpUmiRead en = expected.narrowTo(e);
			Assert.assertEquals(an.base(), en.base());
			Assert.assertEquals(an.quality(), en.quality());
		}
	}
}
