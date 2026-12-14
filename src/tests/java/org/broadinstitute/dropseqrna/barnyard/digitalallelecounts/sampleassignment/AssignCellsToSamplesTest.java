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
package org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.sampleassignment;

import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalList;
import htsjdk.samtools.util.Log;
import htsjdk.samtools.util.PeekableIterator;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.vcf.VCFFileReader;

import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SNPInfoCollection;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.sampleassignment.AssignCellsToSamples;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.sampleassignment.CellCollectionSampleLikelihoodCollection;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.sampleassignment.CellSampleLikelihoodCollection;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.sampleassignment.SampleGenotypeProbabilities;
import org.broadinstitute.dropseqrna.utils.TestUtils;
import org.broadinstitute.dropseqrna.vcftools.SampleAssignmentVCFUtils;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import picard.nio.PicardHtsPath;

import java.io.File;
import java.io.IOException;
import java.text.DecimalFormat;
import java.util.*;
import java.util.function.Function;
import java.util.stream.Collectors;
import java.util.stream.Stream;

public class AssignCellsToSamplesTest {

	private final static String rootDir="testdata/org/broadinstitute/dropseq/barnyard/digitalallelecounts/sampleassignment/";
	
	private final File INPUT_BAM = new File(rootDir+"/small_data_retagged.sam");

	private final File VCF = new File (rootDir+"/test_missing_data.vcf");
	private final File VCFC = new File (rootDir+"/test_missing_data.vcf.gz");
	private final File VCF_NON_CANONICAL=new File(rootDir+"/test_non_canonical_base.vcf.gz");
	private final File VCF_FAIL_FAST = new File (rootDir+"/test_fail_fast_umi_threshold.vcf.gz");
	
	private final File CONTAMINATION_FILE=new File (rootDir+"/small_data.contamination.txt");
	private final File MAF_ESIMATE_FILE=new File (rootDir+"/small_data.minor_allele_freq.txt");
	
	private final File EXPECTED_OUTPUT=new File (rootDir+"/small_data.donor_assignment.txt");
	private final File EXPECTED_VERBOSE_OUTPUT= new File (rootDir+"/small_data.donor_assignment.verbose.txt.gz");
	
	private final File ANSWER_KEY=new File (rootDir+"/small_data.donor_assignment.answer_key.txt");
	private final File EXPECTED_OUTPUT_ANSWER_KEY=new File (rootDir+"/small_data.donor_assignment_with_key.txt");
	
	private final File EXPECTED_CONTAM_OUTPUT= new File (rootDir+"/small_data_contam.donor_assignment.txt");
	private final File EXPECTED_CONTAM_VERBOSE_OUTPUT= new File (rootDir+"/small_data_contam.donor_assignment.verbose.txt.gz");
	
	private final File EXPECTED_MAXLIKE_OUTPUT=new File (rootDir+"/small_data.donor_assignment.maxLike_10.txt");	
	private final File EXPECTED_MAXLIKE_VERBOSE_OUTPUT= new File (rootDir+"/small_data.donor_assignment.maxLike_10.verbose.gz");
	
	private final File WRONG_SAMPLE_LIST=new File(rootDir+"/wrong_sample_list.txt");
	private final File DUPLICATE_SAMPLE_LIST=new File(rootDir+"/duplicate_sample_list.txt");
	
	/**********
	 * TESTS FOR SNPS THAT OCCUR ON MULTIPLE READS/UMIS
	 **********/
	
	
	private final File ONE_READ_TWO_SNPS_BAM = new File(rootDir+"/read_multiple_snps.bam");
	private final File ONE_UMI_TWO_SNPS_BAM = new File(rootDir+"/umi_multiple_snps.bam");
	private final File MULTI_SNP_TEST_VCF = new File (rootDir+"/multiple_snp_tests_small.vcf.gz");

	@Test
	/**
	 * The goal of this test is to see if the number of informative SNPs is one for a single read with two SNPs.
	 * @throws IOException
	 */
	public void testTwoSNPsOnRead() throws IOException {
		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.ONE_READ_TWO_SNPS_BAM));
		assigner.VCF = new PicardHtsPath(this.MULTI_SNP_TEST_VCF);
		// the SNPs in this VCF are hom-ref in every donor; keep them, since the test counts SNPs per read/UMI, not donors.
		assigner.RETAIN_MONOMORPIC_SNPS=true;
		assigner.NUM_BARCODES=10; // more than enough
		assigner.OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		int result = assigner.doWork();
		Assert.assertEquals(result, 0);
		
		CellCollectionSampleLikelihoodCollection cslc = CellCollectionSampleLikelihoodCollection.parseFile(assigner.OUTPUT);
		CellSampleLikelihoodCollection r = cslc.getLikelihoodCollection("ATCGTAGGTCCCACGA");
		// this cell should have a single SNP/UMI
		Assert.assertEquals(r.getNumSNPs(), 1);
		Assert.assertEquals(r.getNumUMIs(), 1);											
	}
	
	@Test
	/**
	 * The goal of this test is to see if the number of informative SNPs is one for a single read with two SNPs.
	 * @throws IOException
	 */
	public void testTwoSNPsOnUMI() throws IOException {
		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.ONE_UMI_TWO_SNPS_BAM));
		assigner.VCF = new PicardHtsPath(this.MULTI_SNP_TEST_VCF);
		// the SNPs in this VCF are hom-ref in every donor; keep them, since the test counts SNPs per read/UMI, not donors.
		assigner.RETAIN_MONOMORPIC_SNPS=true;
		assigner.NUM_BARCODES=10; // more than enough
		assigner.OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		int result = assigner.doWork();
		Assert.assertEquals(result, 0);
		
		CellCollectionSampleLikelihoodCollection cslc = CellCollectionSampleLikelihoodCollection.parseFile(assigner.OUTPUT);
		CellSampleLikelihoodCollection r = cslc.getLikelihoodCollection("ATCGTAGGTCCCACGA");
		// this cell should have a single SNP/UMI.
		// The "trick" is that there is one SNP per read, but the two reads are from the same UMI.
		Assert.assertEquals(r.getNumSNPs(), 1);
		Assert.assertEquals(r.getNumUMIs(), 1);											
	}
	

	
	/***********************
	 * Other Tests
	 ***********************/
	
	@Test 
	// Two SNPs (rs3,rs4) have non-canonical bases (*,N).  
	// These SNPs should be filtered out, such that the data appears to be the original VCF.
	public void testNonCannonicalBase() throws IOException {
		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCF_NON_CANONICAL);
		assigner.NUM_BARCODES=10; // more than enough
		assigner.OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		assigner.VCF_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".vcf", "idx");
		assigner.BAM_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".informative.bam");
		assigner.VERBOSE_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".verbose.gz");
		assigner.VERBOSE_BEST_DONOR_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".best_verbose.gz");
		int result = assigner.doWork();
		Assert.assertEquals(result, 0);
		Assert.assertTrue(TestUtils.testFilesSame(EXPECTED_OUTPUT, assigner.OUTPUT));
		assertVerboseOutputSame(EXPECTED_VERBOSE_OUTPUT, assigner.VERBOSE_OUTPUT);
		
	}

	private static final DecimalFormat Format12DecimalPlaces = new DecimalFormat("0.############");
	private static Object format12DecimalPlaces(final String s) {
		return Format12DecimalPlaces.format(Double.valueOf(s));
	}
	final Map<Integer, Function<String, Object>> VerboseOutputTransformerMap = new HashMap<>();
	{
		VerboseOutputTransformerMap.put(13, AssignCellsToSamplesTest::format12DecimalPlaces);
		VerboseOutputTransformerMap.put(14, AssignCellsToSamplesTest::format12DecimalPlaces);
		VerboseOutputTransformerMap.put(15, AssignCellsToSamplesTest::format12DecimalPlaces);
		VerboseOutputTransformerMap.put(16, AssignCellsToSamplesTest::format12DecimalPlaces);
	}
	private void assertVerboseOutputSame(final File expected, final File actual) {
		Assert.assertTrue(TestUtils.testTabularFilesSame(expected, actual, VerboseOutputTransformerMap));
	}

	@DataProvider(name = "numThreads")
	public Object[][] numThreads() {
		return new Object[][]{{1}, {4}};
	}

	// Runs single-threaded and with multi-threaded VCF decoding; both must produce the same expected outputs.
	// With more than one thread VCF_OUTPUT is written on a background thread, so it is also compared to a 1-thread run.
	@Test(dataProvider = "numThreads")
	public void testEndToEnd(final int numThreads) throws IOException {
		AssignCellsToSamples assigner = runEndToEnd(numThreads);
		Assert.assertTrue(TestUtils.testFilesSame(EXPECTED_OUTPUT, assigner.OUTPUT));
		assertVerboseOutputSame(EXPECTED_VERBOSE_OUTPUT, assigner.VERBOSE_OUTPUT);
		if (numThreads > 1)
			Assert.assertTrue(TestUtils.testFilesSame(runEndToEnd(1).VCF_OUTPUT, assigner.VCF_OUTPUT));
	}

	// The likelihoods are added on several walk threads and merged at the end.  The test data fits in one batch of SNPs, so only one
	// thread has data and the sums are exact.
	@Test
	public void testDefaultLikelihoodThreads() {
		AssignCellsToSamples a = new AssignCellsToSamples();
		int[][] numToExpected = {{1, 1}, {2, 1}, {3, 1}, {4, 2}, {8, 4}, {16, 8}};
		for (int[] pair : numToExpected) {
			a.NUM_THREADS = pair[0];
			Assert.assertEquals(a.getLikelihoodThreads(), pair[1], "NUM_THREADS " + pair[0]);
		}
		a.LIKELIHOOD_THREADS = 3;
		Assert.assertEquals(a.getLikelihoodThreads(), 3);
		AssignCellsToSamples invalid = makeValidAssigner();
		invalid.LIKELIHOOD_THREADS = 0;
		Assert.assertTrue(joined(invalid.customCommandLineValidation()).contains("LIKELIHOOD_THREADS"));
	}

	@Test
	public void testEndToEndLikelihoodThreads() {
		AssignCellsToSamples assigner = runEndToEnd(4, 3, false);
		Assert.assertTrue(TestUtils.testFilesSame(EXPECTED_OUTPUT, assigner.OUTPUT));
	}

	// With several threads a .vcf.gz VCF_OUTPUT is written by ParallelVariantContextWriter; it must hold the same records as the
	// 1-thread output and come with a usable index.
	@Test
	public void testEndToEndBlockCompressedVcfOutput() {
		AssignCellsToSamples expected = runEndToEnd(1);
		AssignCellsToSamples actual = runEndToEnd(4, 1, false, ".vcf.gz", "tbi");
		Assert.assertTrue(TestUtils.testFilesSame(EXPECTED_OUTPUT, actual.OUTPUT));
		List<String> expectedRecords = new ArrayList<>();
		List<String> actualRecords = new ArrayList<>();
		try (htsjdk.variant.vcf.VCFFileReader e = new htsjdk.variant.vcf.VCFFileReader(expected.VCF_OUTPUT, false);
				htsjdk.variant.vcf.VCFFileReader a = new htsjdk.variant.vcf.VCFFileReader(actual.VCF_OUTPUT, true)) {
			e.forEach(vc -> expectedRecords.add(vc.toStringWithoutGenotypes() + vc.getGenotypes()));
			a.forEach(vc -> actualRecords.add(vc.toStringWithoutGenotypes() + vc.getGenotypes()));
		}
		Assert.assertFalse(expectedRecords.isEmpty());
		Assert.assertEquals(actualRecords, expectedRecords);
	}

	private AssignCellsToSamples runEndToEnd(final int numThreads) {
		return runEndToEnd(numThreads, 1, true);
	}

	private AssignCellsToSamples runEndToEnd(final int numThreads, final int likelihoodThreads, final boolean verbose) {
		return runEndToEnd(numThreads, likelihoodThreads, verbose, ".vcf", "idx");
	}

	private AssignCellsToSamples runEndToEnd(final int numThreads, final int likelihoodThreads, final boolean verbose,
			final String vcfOutputSuffix, final String vcfIndexExtension) {
		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.NUM_THREADS = numThreads;
		assigner.LIKELIHOOD_THREADS = likelihoodThreads;
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCFC);
		assigner.NUM_BARCODES=10; // more than enough
		assigner.OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		assigner.VCF_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", vcfOutputSuffix, vcfIndexExtension);
		assigner.BAM_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".informative.bam");
		if (verbose) {
			assigner.VERBOSE_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".verbose.gz");
			assigner.VERBOSE_BEST_DONOR_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".best_verbose.gz");
		}
		Assert.assertEquals(assigner.doWork(), 0);
		return assigner;
	}

	
	/**
	 * Uses a sample list that has entries not in the VCF.
	 * @throws IOException
	 */
	@Test(expectedExceptions = { IllegalArgumentException.class } )
	public void testEndToEndWrongSampleList() throws IOException {
		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCFC);
		assigner.SAMPLE_FILE=WRONG_SAMPLE_LIST;
		assigner.NUM_BARCODES=10; // more than enough
		assigner.OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		assigner.VCF_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".vcf", "idx");
		assigner.BAM_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".informative.bam");
		assigner.VERBOSE_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".verbose.gz");
		assigner.VERBOSE_BEST_DONOR_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".best_verbose.gz");
		int result = assigner.doWork();
		Assert.assertEquals(result, 0);		
	}	
	
	/**
	 * Uses a sample list that has duplicate entries of those in the VCF
	 * @throws IOException
	 */
	@Test(expectedExceptions = { IllegalArgumentException.class } )
	public void testEndToEndDuplicatesInSampleList() throws IOException {
		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCFC);
		assigner.SAMPLE_FILE=DUPLICATE_SAMPLE_LIST;
		assigner.NUM_BARCODES=10; // more than enough
		assigner.OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		assigner.VCF_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".vcf", "idx");
		assigner.BAM_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".informative.bam");
		assigner.VERBOSE_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".verbose.gz");
		assigner.VERBOSE_BEST_DONOR_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".best_verbose.gz");
		int result = assigner.doWork();
		Assert.assertEquals(result, 0);		
	}
	
	/**
	 * The BAM contains variants on contig HUMAN_1 and the VCF only contains variants on HUMAN_2, though 
	 * the data sets both contain the proper contigs in the sequence dictionary.
	 * @throws IOException
	 */
	@Test(expectedExceptions = { IllegalStateException.class } )
	public void testFailFastUMIThreshold() throws IOException {
		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCF_FAIL_FAST);
		assigner.TRANSCRIBED_SNP_FAIL_FAST_THRESHOLD = 5;
		assigner.NUM_BARCODES=10; // more than enough
		assigner.OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		assigner.VCF_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".vcf", "idx");
		assigner.BAM_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".informative.bam");
		assigner.VERBOSE_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".verbose.gz");
		assigner.VERBOSE_BEST_DONOR_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".best_verbose.gz");
		int result = assigner.doWork();
		Assert.assertEquals(result, 0);		
	}
	
	// 
	@Test
	public void testEndToEndAnswerKey() throws IOException {
		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCFC);
		assigner.NUM_BARCODES=10; // more than enough
		assigner.OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		assigner.BAM_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".informative.bam");
		assigner.VERBOSE_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".verbose.gz");
		assigner.VERBOSE_BEST_DONOR_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".best_verbose.gz");
		assigner.ANSWER_KEY_FILE=ANSWER_KEY;
		
		int result = assigner.doWork();
		Assert.assertEquals(result, 0);
		Assert.assertTrue(TestUtils.testFilesSame(EXPECTED_OUTPUT_ANSWER_KEY, assigner.OUTPUT));	
		
		
	}

	@Test
	public void testEndToEndMaxLikelihood() throws IOException {
		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCFC);
		assigner.NUM_BARCODES=10; // more than enough
		assigner.MAX_ERROR_RATE=0.1; // -1 per UMI when the donor is homozygous with the wrong allele is the "max" score.
		assigner.OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		assigner.BAM_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".informative.bam");
		assigner.VERBOSE_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".verbose.gz");
		assigner.VERBOSE_BEST_DONOR_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".best_verbose.gz");
		int result = assigner.doWork();
		Assert.assertEquals(result, 0);
		Assert.assertTrue(TestUtils.testFilesSame(EXPECTED_MAXLIKE_OUTPUT, assigner.OUTPUT));
		assertVerboseOutputSame(EXPECTED_MAXLIKE_VERBOSE_OUTPUT, assigner.VERBOSE_OUTPUT);
	}

	@Test (enabled=true)
	public void testEndToEndWithContamination() throws IOException {

		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCFC);
		assigner.NUM_BARCODES=10; // more than enough
		assigner.OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		assigner.BAM_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".informative.bam");
		assigner.VERBOSE_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".verbose.gz");
		assigner.VERBOSE_BEST_DONOR_OUTPUT=TestUtils.getTempReportFile("AssignCellsToSamples.", ".best_verbose.gz");
		assigner.CELL_CONTAMINATION_ESTIMATE_FILE=CONTAMINATION_FILE;
		assigner.ALLELE_FREQUENCY_ESTIMATE_FILE=MAF_ESIMATE_FILE;
		
		int result = assigner.doWork();
		Assert.assertEquals(result, 0);		
		Assert.assertTrue(TestUtils.testFilesSame(EXPECTED_CONTAM_OUTPUT, assigner.OUTPUT));
		assertVerboseOutputSame(EXPECTED_CONTAM_VERBOSE_OUTPUT, assigner.VERBOSE_OUTPUT);
		
	}
	
	// set up for real world data to test a more rare bug.
	@Test(enabled=false)
	public void testfilterVerboseToBest() {
		File donorAssignments = new File ("/downloads/dropulation_global_likelihood/d21Ngn2plusGlia_H10.new.donor_assignments.txt");
		File verboseDonorAssignments = new File ("/downloads/dropulation_global_likelihood/d21Ngn2plusGlia_H10.new.verbose.donor_assignments.txt.gz");
		File out = new File ("/downloads/dropulation_global_likelihood/d21Ngn2plusGlia_H10.new.best_donor_verbose.donor_assignments.txt.gz");
		
		CellCollectionSampleLikelihoodCollection likelihoodCollection = CellCollectionSampleLikelihoodCollection.parseFile(donorAssignments);
		
		AssignCellsToSamples.filterVerboseToBest(verboseDonorAssignments, out, likelihoodCollection);
		
	}
	
	@Test
	public void testFilterVerboseToBest () throws IOException {
		File singleDonorLikelihoodFile = new File (rootDir + "/singleDonorAssignments_10_cells.txt");
		File verboseOutput = new File (rootDir + "/singleDonorAssignments_10_cells.verbose.txt.gz");		
		File tempOutput=File.createTempFile("testFilterVerboseToBest", ".txt.gz");
		File EXPECTED_OUTPUT = new File (rootDir + "/singleDonorAssignments_10_cells.verbose_best.txt.gz");
		
		tempOutput.deleteOnExit();
		CellCollectionSampleLikelihoodCollection cslc = CellCollectionSampleLikelihoodCollection.parseFile(singleDonorLikelihoodFile);
		AssignCellsToSamples.filterVerboseToBest(verboseOutput, tempOutput, cslc);
		
		Assert.assertTrue(TestUtils.testFilesSame(EXPECTED_OUTPUT, tempOutput));
		
	}
	

	
	@Test
	// don't add missing values.
	public void testprocessSNP () {

		AssignCellsToSamples assigner = new AssignCellsToSamples();  
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCF);
		assigner.NUM_BARCODES=10;

		final VCFFileReader vcfReader = new VCFFileReader(this.VCF, false);
		List<String> vcfSamples =assigner.getVCFSamples(vcfReader);
		final SNPInfoCollection snpIntervals = SampleAssignmentVCFUtils.getSNPInfoCollection(this.VCF, vcfSamples, false, assigner.GQ_THRESHOLD, assigner.FRACTION_SAMPLES_PASSING, null, null, false, null);

		final PeekableIterator<VariantContext> vcfIterator = SampleAssignmentVCFUtils.getVCFIterator(vcfReader, vcfSamples, assigner.RETAIN_MONOMORPIC_SNPS, assigner.GQ_THRESHOLD, assigner.FRACTION_SAMPLES_PASSING, null, null);		
		List<String> cellBarcodes= assigner.getCellBarcodes();
		PeekableIterator<List<SampleGenotypeProbabilities>> sampleGenotypeIterator = assigner.prepareIterator(snpIntervals, cellBarcodes);

		CellCollectionSampleLikelihoodCollection likelihoodCollection = new CellCollectionSampleLikelihoodCollection(0.1, null, vcfSamples);
		// Set<String> sampleNames = new HashSet<String>();
		// sampleNames.add("FOO");

		while (vcfIterator.hasNext() && sampleGenotypeIterator.hasNext()) {
			VariantContext vc = vcfIterator.next();
			List<SampleGenotypeProbabilities> pileUpsSingleSNP = sampleGenotypeIterator.next();
			likelihoodCollection=assigner.processSNP(vc, pileUpsSingleSNP, likelihoodCollection, false);
		}

		// [snp [HUMAN_1:76227022-76227022	-	rs1] cell [ATCAGGGACAGA] [A, A] [37, 8], snp [HUMAN_1:76227022-76227022	-	rs1] cell [TTGCCTTACGCG] [A, G] [27, 27]]
		// FOO: A/A, BAR: A/A, FOO2: A/G, BAR2:G/G, MISSING: NA
		CellSampleLikelihoodCollection cell1 = likelihoodCollection.getLikelihoodCollection("ATCAGGGACAGA");
		Double like=cell1.getLoglikelihood("FOO");
		Assert.assertEquals(like, -0.6935748, 0.000001);
		like = cell1.getLoglikelihood("BAR");
		Assert.assertEquals(like, -0.6935748, 0.000001);
		like = cell1.getLoglikelihood("FOO2");
		Assert.assertEquals(like, -2.60206, 0.000001);
		like = cell1.getLoglikelihood("BAR2");
		Assert.assertEquals(like, -4, 0.000001);
		like = cell1.getLoglikelihood("MISSING");
		Assert.assertEquals(like, 0d);

		CellSampleLikelihoodCollection cell2 = likelihoodCollection.getLikelihoodCollection("TTGCCTTACGCG");
		like=cell2.getLoglikelihood("FOO");
		Assert.assertEquals(like, -1.647817, 0.000001);
		like = cell2.getLoglikelihood("BAR");
		Assert.assertEquals(like, -1.647817, 0.000001);
		like = cell2.getLoglikelihood("FOO2");
		Assert.assertEquals(like, -0.693575, 0.000001);
		like = cell2.getLoglikelihood("BAR2");
		Assert.assertEquals(like, -1.137272, 0.000001);
		like = cell2.getLoglikelihood("MISSING");
		Assert.assertEquals(like, 0d);

	}

	@Test
	// don't add missing values.
	public void testprocessSNPWithMissingValues () {

		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD=30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCF);
		assigner.NUM_BARCODES=10;

		final VCFFileReader vcfReader = new VCFFileReader(this.VCF, false);
		List<String> vcfSamples =assigner.getVCFSamples(vcfReader);
		final SNPInfoCollection snpIntervals = SampleAssignmentVCFUtils.getSNPInfoCollection(this.VCF, vcfSamples, false, assigner.GQ_THRESHOLD, assigner.FRACTION_SAMPLES_PASSING, null, null, false, null);
		final PeekableIterator<VariantContext> vcfIterator = SampleAssignmentVCFUtils.getVCFIterator(vcfReader, vcfSamples, assigner.RETAIN_MONOMORPIC_SNPS, assigner.GQ_THRESHOLD, assigner.FRACTION_SAMPLES_PASSING, null, null);
		List<String> cellBarcodes= assigner.getCellBarcodes();
		
		PeekableIterator<List<SampleGenotypeProbabilities>> sampleGenotypeIterator = assigner.prepareIterator(snpIntervals, cellBarcodes);

		CellCollectionSampleLikelihoodCollection likelihoodCollection = new CellCollectionSampleLikelihoodCollection(0.1, null, vcfSamples);
		// Set<String> sampleNames = new HashSet<String>();
		// sampleNames.add("FOO");

		while (vcfIterator.hasNext() && sampleGenotypeIterator.hasNext()) {
			VariantContext vc = vcfIterator.next();
			List<SampleGenotypeProbabilities> pileUpsSingleSNP = sampleGenotypeIterator.next();
			likelihoodCollection=assigner.processSNP(vc, pileUpsSingleSNP, likelihoodCollection, true);
		}

		// [snp [HUMAN_1:76227022-76227022	-	rs1] cell [ATCAGGGACAGA] [A, A] [37, 8], snp [HUMAN_1:76227022-76227022	-	rs1] cell [TTGCCTTACGCG] [A, G] [27, 27]]
		// FOO: A/A, BAR: A/A, FOO2: A/G, BAR2:G/G, MISSING: NA
		CellSampleLikelihoodCollection cell1 = likelihoodCollection.getLikelihoodCollection("ATCAGGGACAGA");
		Double like=cell1.getLoglikelihood("FOO");
		Assert.assertEquals(like, -0.6935748, 0.000001);
		like = cell1.getLoglikelihood("BAR");
		Assert.assertEquals(like, -0.6935748, 0.000001);
		like = cell1.getLoglikelihood("FOO2");
		Assert.assertEquals(like, -2.60206, 0.000001);
		like = cell1.getLoglikelihood("BAR2");
		Assert.assertEquals(like, -4, 0.000001);
		like = cell1.getLoglikelihood("MISSING");
		// missing value is set?
		Assert.assertNotSame(like, null);
		// value is correct?
		Assert.assertEquals(like, -1.489455, 0.000001);

		CellSampleLikelihoodCollection cell2 = likelihoodCollection.getLikelihoodCollection("TTGCCTTACGCG");
		like=cell2.getLoglikelihood("FOO");
		Assert.assertEquals(like, -1.647817, 0.000001);
		like = cell2.getLoglikelihood("BAR");
		Assert.assertEquals(like, -1.647817, 0.000001);
		like = cell2.getLoglikelihood("FOO2");
		Assert.assertEquals(like, -0.693575, 0.000001);
		like = cell2.getLoglikelihood("BAR2");
		Assert.assertEquals(like, -1.137272, 0.000001);
		like = cell2.getLoglikelihood("MISSING");
		Assert.assertNotSame(like, null);
		// value is correct?
		Assert.assertEquals(like, -0.9295926, 0.000001);
	}







	@Test
	public void testcompareRecords1() {
		// sgp before vc.
		SampleGenotypeProbabilities sgp = new SampleGenotypeProbabilities(new Interval("chr1", 5, 5), "cell");
		VariantContext vc = getVariantContext("chr1", 10);
		AssignCellsToSamples assign = new AssignCellsToSamples();
		int cmp = assign.compareRecords(sgp, vc, null);
		Assert.assertTrue(cmp<0);
	}

	@Test
	public void testcompareRecords2() {
		// vc before sgp
		SampleGenotypeProbabilities sgp = new SampleGenotypeProbabilities(new Interval("chr1", 10, 10), "cell");
		VariantContext vc = getVariantContext("chr1", 5);
		// sgp before vc.
		AssignCellsToSamples assign = new AssignCellsToSamples();
		int cmp = assign.compareRecords(sgp, vc, null);
		Assert.assertTrue(cmp>0);
	}


	@Test
	public void testcompareRecords3() {
		SampleGenotypeProbabilities sgp = new SampleGenotypeProbabilities(new Interval("chr1", 10, 10), "cell");
		VariantContext vc = getVariantContext("chr1", 10);
		// sgp equal to vc.
		AssignCellsToSamples assign = new AssignCellsToSamples();
		int cmp = assign.compareRecords(sgp, vc, null);
		Assert.assertTrue(cmp==0);
	}

	private VariantContext getVariantContext (final String chr, final int start) {
		VariantContextBuilder b = new VariantContextBuilder();
		String [] all = {"A", "G"};
		b.alleles(all);
		b.start(start);
		b.stop(start);
		b.chr(chr);
		return b.make();
	}

	/**********
	 * COMMAND LINE VALIDATION AND OPTIONAL INPUT/OUTPUT PATHS
	 **********/

	/** An assigner with just enough set to pass base validation; each test then perturbs one thing. */
	private AssignCellsToSamples makeValidAssigner() {
		AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD = 30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(this.VCFC);
		assigner.NUM_BARCODES = 10;
		assigner.OUTPUT = TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		return assigner;
	}

	private static String joined(final String[] errors) {
		return errors == null ? "" : String.join("\n", errors);
	}

	@Test
	public void testValidationAcceptsValidArguments() {
		Assert.assertNull(makeValidAssigner().customCommandLineValidation());
	}

	@Test
	public void testValidationContaminationRequiresAlleleFrequency() {
		AssignCellsToSamples a = makeValidAssigner();
		a.CELL_CONTAMINATION_ESTIMATE_FILE = CONTAMINATION_FILE;
		Assert.assertTrue(joined(a.customCommandLineValidation()).contains("ALLELE_FREQUENCY_ESTIMATE_FILE"));

		a = makeValidAssigner();
		a.ALLELE_FREQUENCY_ESTIMATE_FILE = MAF_ESIMATE_FILE;
		Assert.assertTrue(joined(a.customCommandLineValidation()).contains("CELL_CONTAMINATION_ESTIMATE_FILE"));
	}

	@Test
	public void testValidationContaminationIgnoresErrorRates() {
		AssignCellsToSamples a = makeValidAssigner();
		a.CELL_CONTAMINATION_ESTIMATE_FILE = CONTAMINATION_FILE;
		a.ALLELE_FREQUENCY_ESTIMATE_FILE = MAF_ESIMATE_FILE;
		a.MAX_ERROR_RATE = 0.1;
		a.FIXED_ERROR_RATE = 0.05;
		Assert.assertNull(a.customCommandLineValidation());
		Assert.assertNull(a.MAX_ERROR_RATE);
		Assert.assertNull(a.FIXED_ERROR_RATE);
	}

	@Test
	public void testValidationErrorRateWithoutContamination() {
		AssignCellsToSamples a = makeValidAssigner();
		a.FIXED_ERROR_RATE = 0.05;
		Assert.assertNull(a.customCommandLineValidation());
		Assert.assertEquals(a.FIXED_ERROR_RATE, 0.05);

		a = makeValidAssigner();
		a.MAX_ERROR_RATE = 0.1;
		Assert.assertNull(a.customCommandLineValidation());
		Assert.assertEquals(a.MAX_ERROR_RATE, 0.1);
	}

	@Test
	public void testValidationBestDonorRequiresVerbose() {
		AssignCellsToSamples a = makeValidAssigner();
		a.VERBOSE_BEST_DONOR_OUTPUT = TestUtils.getTempReportFile("AssignCellsToSamples.", ".best_verbose.gz");
		Assert.assertTrue(joined(a.customCommandLineValidation()).contains("VERBOSE_OUTPUT"));
		a.VERBOSE_OUTPUT = TestUtils.getTempReportFile("AssignCellsToSamples.", ".verbose.gz");
		Assert.assertNull(a.customCommandLineValidation());
	}

	@Test
	public void testValidationRanges() {
		AssignCellsToSamples a = makeValidAssigner();
		a.FRACTION_SAMPLES_PASSING = 1.5;
		Assert.assertTrue(joined(a.customCommandLineValidation()).contains("FRACTION_SAMPLES_PASSING"));

		a = makeValidAssigner();
		a.FRACTION_SAMPLES_PASSING = -0.1;
		Assert.assertTrue(joined(a.customCommandLineValidation()).contains("FRACTION_SAMPLES_PASSING"));

		a = makeValidAssigner();
		a.NUM_THREADS = 0;
		Assert.assertTrue(joined(a.customCommandLineValidation()).contains("NUM_THREADS"));
	}

	@Test
	public void testValidationUnindexedVcf() {
		AssignCellsToSamples a = makeValidAssigner();
		a.VCF = new PicardHtsPath(this.VCF);  // uncompressed, no index
		Assert.assertTrue(joined(a.customCommandLineValidation()).contains("not indexed"));
	}

	@Test
	public void testValidationDnaModeDisablesEditDistance() {
		AssignCellsToSamples a = makeValidAssigner();
		a.DNA_MODE = true;
		Assert.assertEquals(a.EDIT_DISTANCE, Integer.valueOf(1));
		Assert.assertNull(a.customCommandLineValidation());
		Assert.assertEquals(a.EDIT_DISTANCE, Integer.valueOf(0));
	}

	@Test
	public void testValidationOptionalFilesMustBeReadable() {
		AssignCellsToSamples a = makeValidAssigner();
		a.CELL_BC_FILE = new File(rootDir, "does_not_exist.txt");
		Assert.assertThrows(RuntimeException.class, a::customCommandLineValidation);
	}

	/** Explicit CELL_BC_FILE with every barcode gives the same result as picking the top N barcodes. */
	@Test
	public void testEndToEndWithCellBarcodeFile() throws IOException {
		final File barcodes = File.createTempFile("cell_barcodes", ".txt");
		barcodes.deleteOnExit();
		final List<String> lines = java.nio.file.Files.readAllLines(EXPECTED_OUTPUT.toPath()).stream()
				.filter(l -> !l.startsWith("#") && !l.isEmpty() && !l.startsWith("cell\t"))
				.map(l -> l.split("\t")[0]).distinct().collect(Collectors.toList());
		java.nio.file.Files.write(barcodes.toPath(), lines);

		AssignCellsToSamples assigner = makeValidAssigner();
		assigner.CELL_BC_FILE = barcodes;
		assigner.VCF_OUTPUT = TestUtils.getTempReportFile("AssignCellsToSamples.", ".vcf.gz", "tbi");
		Assert.assertEquals(assigner.doWork(), 0);
		Assert.assertTrue(TestUtils.testFilesSame(EXPECTED_OUTPUT, assigner.OUTPUT));
		// A .vcf.gz output is block compressed and indexed.
		Assert.assertTrue(assigner.VCF_OUTPUT.length() > 0);
		Assert.assertTrue(new File(assigner.VCF_OUTPUT.getPath() + ".tbi").exists());
	}

	@Test
	public void testNoSnpsPassFilterReturnsError() {
		AssignCellsToSamples assigner = makeValidAssigner();
		assigner.GQ_THRESHOLD = 1000;  // nothing can pass
		Assert.assertEquals(assigner.doWork(), 1);
	}

	@Test
	public void testDnaMode() {
		AssignCellsToSamples assigner = makeValidAssigner();
		assigner.DNA_MODE = true;
		Assert.assertEquals(assigner.doWork(), 0);
		Assert.assertTrue(assigner.OUTPUT.length() > 0);
	}

	@Test
	public void testAnswerKeyBadHeader() throws IOException {
		final File key = File.createTempFile("answer_key", ".txt");
		key.deleteOnExit();
		java.nio.file.Files.write(key.toPath(), Arrays.asList("barcode\tdonor", "AAAA\td1"));
		AssignCellsToSamples assigner = makeValidAssigner();
		assigner.ANSWER_KEY_FILE = key;
		Assert.assertThrows(IllegalArgumentException.class, assigner::readAnswerKey);
	}

	@Test
	public void testAnswerKeyWrongColumnCount() throws IOException {
		final File key = File.createTempFile("answer_key", ".txt");
		key.deleteOnExit();
		java.nio.file.Files.write(key.toPath(), Arrays.asList("cell\tsample", "AAAA\td1\textra"));
		AssignCellsToSamples assigner = makeValidAssigner();
		assigner.ANSWER_KEY_FILE = key;
		// BasicInputParser enforces the 2-column format itself.
		Assert.assertThrows(RuntimeException.class, assigner::readAnswerKey);
	}

	/**
	 * Two records at the same position: the first has the lower minor allele frequency and alt allele G, the second has the
	 * higher MAF and alt allele C.  ACTS must use the second, as SNPInfoCollection does, so the results must be identical
	 * to a VCF that holds only the second record, and VCF_OUTPUT must contain only the second record.
	 */
	@Test
	public void testBestRecordUsedAtDuplicatePosition() throws IOException {
		final String firstPos = "HUMAN_1\t76227022\t";
		final List<String> lines = java.nio.file.Files.readAllLines(this.VCF.toPath());
		final List<String> withDuplicate = new ArrayList<>();
		final List<String> secondOnly = new ArrayList<>();
		final String het = "0/1:16,21:37:99:611,0,481";
		final String duplicate = "HUMAN_1\t76227022\trs1_best\tA\tC\t20088.4\tPASS\t.\tGT:AD:DP:GQ:PL\t" +
				String.join("\t", Collections.nCopies(5, het));
		for (final String line : lines) {
			if (line.startsWith(firstPos)) {
				withDuplicate.add(line);
				withDuplicate.add(duplicate);
				secondOnly.add(duplicate);
			} else {
				withDuplicate.add(line);
				secondOnly.add(line);
			}
		}
		final File dupVcf = File.createTempFile("duplicate_position.", ".vcf");
		final File singleVcf = File.createTempFile("second_only.", ".vcf");
		dupVcf.deleteOnExit();
		singleVcf.deleteOnExit();
		java.nio.file.Files.write(dupVcf.toPath(), withDuplicate);
		java.nio.file.Files.write(singleVcf.toPath(), secondOnly);
		// ACTS requires an index
		for (final File f : Arrays.asList(dupVcf, singleVcf)) {
			final File idx = htsjdk.tribble.Tribble.indexFile(f);
			idx.deleteOnExit();
			htsjdk.tribble.index.IndexFactory.createLinearIndex(f, new htsjdk.variant.vcf.VCFCodec()).write(idx);
		}

		final AssignCellsToSamples dup = runWithVcf(dupVcf);
		final AssignCellsToSamples single = runWithVcf(singleVcf);
		Assert.assertTrue(TestUtils.testFilesSame(single.OUTPUT, dup.OUTPUT));
		assertVerboseOutputSame(single.VERBOSE_OUTPUT, dup.VERBOSE_OUTPUT);

		final List<String> outputIds = new ArrayList<>();
		try (VCFFileReader reader = new VCFFileReader(dup.VCF_OUTPUT, false)) {
			reader.forEach(v -> outputIds.add(v.getID()));
		}
		Assert.assertTrue(outputIds.contains("rs1_best"));
		Assert.assertFalse(outputIds.contains("rs1"));
		// and it must differ from running on the first record alone, so the test can tell the records apart.
		Assert.assertFalse(TestUtils.testFilesSame(runWithVcf(this.VCFC).OUTPUT, dup.OUTPUT));
	}

	private AssignCellsToSamples runWithVcf(final File vcf) {
		final AssignCellsToSamples assigner = new AssignCellsToSamples();
		assigner.GQ_THRESHOLD = 30;
		assigner.INPUT_BAM = Collections.singletonList(new PicardHtsPath(this.INPUT_BAM));
		assigner.VCF = new PicardHtsPath(vcf);
		assigner.NUM_BARCODES = 10;
		assigner.OUTPUT = TestUtils.getTempReportFile("AssignCellsToSamples.", ".output");
		assigner.VCF_OUTPUT = TestUtils.getTempReportFile("AssignCellsToSamples.", ".vcf", "idx");
		assigner.VERBOSE_OUTPUT = TestUtils.getTempReportFile("AssignCellsToSamples.", ".verbose.gz");
		Assert.assertEquals(assigner.doWork(), 0);
		return assigner;
	}
}
