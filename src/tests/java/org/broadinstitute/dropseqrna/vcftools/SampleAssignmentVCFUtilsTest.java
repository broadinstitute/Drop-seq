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
package org.broadinstitute.dropseqrna.vcftools;

import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashSet;
import java.util.List;

import htsjdk.samtools.util.Log;
import htsjdk.samtools.util.PeekableIterator;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFHeaderLine;

public class SampleAssignmentVCFUtilsTest {
    private final File TEST_DATA_DIR = new File("testdata/org/broadinstitute/vcftools");
    private final File TEST_VCF = new File(TEST_DATA_DIR, "test.vcf");
    private final File GOOD_SAMPLES = new File(TEST_DATA_DIR, "samples.lst");
    private final File BAD_SAMPLES = new File(TEST_DATA_DIR, "bad_samples.lst");

    @Test
    public void testSampleNameValidationPositive() {
        SampleAssignmentVCFUtils.validateSampleNamesInVCF(TEST_VCF, GOOD_SAMPLES);
    }

    @Test(expectedExceptions = IllegalArgumentException.class)
    public void testSampleNameValidationNegative() {
        SampleAssignmentVCFUtils.validateSampleNamesInVCF(TEST_VCF, BAD_SAMPLES);
    }

    private static VariantContext site(final int pos, final String... genotypes) {
        final Allele ref = Allele.create("A", true);
        final Allele alt = Allele.create("G");
        final List<Genotype> gts = new ArrayList<>();
        for (int i = 0; i < genotypes.length; i++) {
            final List<Allele> alleles = new ArrayList<>();
            for (final String a : genotypes[i].split("/"))
                alleles.add(a.equals("0") ? ref : alt);
            gts.add(new GenotypeBuilder("d" + (i + 1), alleles).GQ(50).make());
        }
        return new VariantContextBuilder("test", "1", pos, pos, Arrays.asList(ref, alt)).genotypes(gts).passFilters().make();
    }

    /** Monomorphic sites are filtered when the requested donors are all the VCF's donors, and when no donors are requested. */
    @Test
    public void testMonomorphicFilterRunsForAllDonors() {
        final VCFHeader header = new VCFHeader(new LinkedHashSet<VCFHeaderLine>(), Arrays.asList("d1", "d2", "d3"));
        final List<VariantContext> records = Arrays.asList(
                site(1, "0/0", "0/0", "0/0"),   // all hom-ref
                site(2, "1/1", "1/1", "1/1"),   // all hom-var
                site(3, "0/0", "0/1", "1/1"));  // polymorphic
        for (final List<String> samples : Arrays.asList(Arrays.asList("d1", "d2", "d3"), Collections.<String>emptyList())) {
            final PeekableIterator<VariantContext> it = SampleAssignmentVCFUtils.getVCFIterator(header, records.iterator(), samples,
                    false, 0, 0.5, Collections.<String>emptyList(), Log.getInstance(SampleAssignmentVCFUtilsTest.class));
            Assert.assertTrue(it.hasNext());
            Assert.assertEquals(it.next().getStart(), 3);
            Assert.assertFalse(it.hasNext());
        }
        // retaining monomorphic sites keeps all three.
        final PeekableIterator<VariantContext> it = SampleAssignmentVCFUtils.getVCFIterator(header, records.iterator(), Arrays.asList("d1", "d2", "d3"),
                true, 0, 0.5, Collections.<String>emptyList(), Log.getInstance(SampleAssignmentVCFUtilsTest.class));
        int n = 0;
        while (it.hasNext()) { it.next(); n++; }
        Assert.assertEquals(n, 3);
    }

    private final Path MULTI_SAMPLE_VCF = Path.of("testdata/org/broadinstitute/dropseq/barnyard/digitalallelecounts/sampleassignment/multisample/TTTGCGCGGAGC:ATTGTTTAGGAG.vcf.gz");

    private PeekableIterator<VariantContext> bestVariantPerPosition(final int numThreads) {
        final List<String> samples;
        try (final VCFFileReader reader = new VCFFileReader(MULTI_SAMPLE_VCF, true)) {
            samples = reader.getFileHeader().getSampleNamesInOrder();
        }
        return SampleAssignmentVCFUtils.getBestVariantPerPositionIterator(MULTI_SAMPLE_VCF, samples, true, 0, 0.0,
                Collections.<String>emptyList(), numThreads, Log.getInstance(SampleAssignmentVCFUtilsTest.class));
    }

    private List<String> positions(final PeekableIterator<VariantContext> it) {
        final List<String> result = new ArrayList<>();
        try (it) {
            while (it.hasNext()) {
                final VariantContext vc = it.next();
                result.add(vc.getContig() + ":" + vc.getStart());
            }
        }
        return result;
    }

    /** The filters running on their own thread, ahead of the consumer, change neither the records nor their order.  The VCF has more than one batch of records. */
    @Test(timeOut = 60000)
    public void testBestVariantPerPositionSameAtAnyThreadCount() {
        final List<String> serial = positions(bestVariantPerPosition(1));
        Assert.assertTrue(serial.size() > 100, "fixture must span more than one read-ahead batch, was " + serial.size());
        Assert.assertEquals(positions(bestVariantPerPosition(4)), serial);
    }

    /** Stopping before the end of the VCF, as the joint walk usually does, stops the reader's threads and the filter thread. */
    @Test(timeOut = 60000)
    public void testBestVariantPerPositionCloseBeforeEnd() throws InterruptedException {
        for (final int numThreads : new int[]{1, 4}) {
            try (final PeekableIterator<VariantContext> it = bestVariantPerPosition(numThreads)) {
                Assert.assertTrue(it.hasNext());
                Assert.assertEquals(it.peek().getStart(), it.next().getStart());
            }
        }
        // The reader's decoding threads and the filter thread are daemon threads that stop shortly after close.
        while (Thread.getAllStackTraces().keySet().stream().anyMatch(t -> t.isAlive()
                && (t.getName().startsWith("ParallelVCFReader-") || t.getName().startsWith("BestVariantPerPositionIterator-filters"))))
            Thread.sleep(50);
    }
}
