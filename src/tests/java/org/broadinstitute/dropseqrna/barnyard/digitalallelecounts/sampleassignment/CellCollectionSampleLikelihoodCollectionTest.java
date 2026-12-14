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

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalList;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import org.broadinstitute.dropseqrna.annotation.functionaldata.FunctionalDataProcessorStrategy;
import org.broadinstitute.dropseqrna.barnyard.GeneFunctionCommandLineBase;
import org.testng.Assert;
import org.apache.commons.lang3.RandomStringUtils;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SNPUMIBasePileup;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SNPUMIBasePileupIterator;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SortOrder;
import org.broadinstitute.dropseqrna.utils.readiterators.SamHeaderAndIterator;
import org.broadinstitute.dropseqrna.utils.readiterators.StrandStrategy;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import picard.annotation.LocusFunction;

import java.io.File;
import java.util.*;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

public class CellCollectionSampleLikelihoodCollectionTest {

	private final static String rootDir="testdata/org/broadinstitute/dropseq/barnyard/digitalallelecounts/sampleassignment/";
	
	private final File INPUT_BAM = new File(
			"testdata/org/broadinstitute/dropseq/barnyard/digitalallelecounts/smallTest_snpUMIPileUp_retagged.sam");
	private final File snpIntervalsFile = new File(
			"testdata/org/broadinstitute/dropseq/barnyard/digitalallelecounts/hek_cells_2snps.intervals");

	private final File likelihoodFile = new File(
			"testdata/org/broadinstitute/dropseq/barnyard/digitalallelecounts/sampleassignment/donor.assignments.txt");

	private final String cellBarcodeTag = "XC";
	private final String molBCTag = "XM";
	private final String snpTag = "YS";
	private final int readMQ = 10;

	private String GENE_NAME_TAG="gn";
	private String GENE_STRAND_TAG="gs";
	private String GENE_FUNCTION_TAG="gf";
	private StrandStrategy STRAND_STRATEGY = StrandStrategy.SENSE;

	private FunctionalDataProcessorStrategy FUNCTION_STRATEGY = GeneFunctionCommandLineBase.DEFAULT_FUNCTIONAL_STRATEGY;
	private List<LocusFunction> LOCUS_FUNCTION_LIST=new ArrayList<LocusFunction>(Arrays.asList(LocusFunction.CODING, LocusFunction.UTR));

	@Test
	public void testParsing () {
		CellCollectionSampleLikelihoodCollection result = CellCollectionSampleLikelihoodCollection.parseFile(this.likelihoodFile);
		CellSampleLikelihoodCollection r = result.getLikelihoodCollection("CACGCAGGAGTG");
		Assert.assertEquals(9827, r.getNumSNPs());
		Assert.assertEquals(25077, r.getNumUMIs());
		// if you can infer these correctly, you probably did it right!
		Assert.assertEquals(1.0676E3, r.getBestSampleAssignment().getLogLikelihoodRatio(), 0.0001);
		Assert.assertEquals("WA13_P33_140530", r.getBestSampleAssignment().getSample());

		CellSampleLikelihoodCollection r2 = result.getLikelihoodCollection("GCAAGTCCAGCC");
		Assert.assertEquals(396, r2.getNumSNPs());
		Assert.assertEquals(453, r2.getNumUMIs());
		// if you can infer these correctly, you probably did it right!
		Assert.assertEquals(3.1779E1, r2.getBestSampleAssignment().getLogLikelihoodRatio(), 0.0001);
		Assert.assertEquals("Genea43_P12_150104", r2.getBestSampleAssignment().getSample());

	}
	
	@Test
	// a=read.table("testdata/org/broadinstitute/dropseq/private/barnyard/digitalallelecounts/sampleassignment/donor.assignments.txt", header=T, stringsAsFactors=F)
	// sort(a[a$cell=="CACGCAGGAGTG",7:dim(a)[2]], decreasing=T)
	public void testGetDonorsRankedByAssignmentLikelihood () {
		CellCollectionSampleLikelihoodCollection result = CellCollectionSampleLikelihoodCollection.parseFile(this.likelihoodFile);
		CellSampleLikelihoodCollection c = result.getLikelihoodCollection("CACGCAGGAGTG");		
		List<String> donorsByRank= c.getDonorsRankedByAssignmentLikelihood();
		// first 4 WA13_P33_140530 WA7_P33_140529 WA14_P21_131206 CSES15_P26_140611
		// last 4 MShef13_P16_14_0715 CHB8_P26_140723 HUES45_P21_131206 HES3_NKX2.1GFP_P10_13_0903
		List<String> expectedTop4 = Arrays.asList("WA13_P33_140530", "WA7_P33_140529", "WA14_P21_131206", "CSES15_P26_140611");
		List<String> expectedBottom4 = Arrays.asList("MShef13_P16_14_0715", "CHB8_P26_140723", "HUES45_P21_131206", "HES3_NKX2.1GFP_P10_13_0903");
		List<String> top4=donorsByRank.subList(0, 4);
		List<String> bot4 = donorsByRank.subList(125, 129);
		
		Assert.assertNotSame(expectedTop4, top4);
		Assert.assertNotSame(expectedBottom4, bot4);
		
	}

	@Test
	public void updateSNPUMICountsTest() {
		List<String> barcodes = new ArrayList<>();
		barcodes.add("ATCAGGGACAGA");
		barcodes.add("TTGCCTTACGCG");
		int editDistance=1;

		SampleGenotypeProbabilitiesIterator iter = prepIterFromFile(barcodes, editDistance);

		CellCollectionSampleLikelihoodCollection likelihoodCollection = new CellCollectionSampleLikelihoodCollection(Collections.EMPTY_LIST);
		while (iter.hasNext()) {
			SampleGenotypeProbabilities p = iter.next();
			likelihoodCollection.updateNumObservations(p);
		}
		// snp [HUMAN_1:76227022-76227022	+	HUMAN_1:76227022] cell [ATCAGGGACAGA] [G, A, G, A] [37, 8, 32, 8]
		// snp [HUMAN_1:76227022-76227022	+	HUMAN_1:76227022] cell [TTGCCTTACGCG] [G, A, A] [34, 37, 18]

		CellSampleLikelihoodCollection cslc = likelihoodCollection.getLikelihoodCollection("ATCAGGGACAGA");
		Assert.assertEquals(1, cslc.getNumSNPs());
		Assert.assertEquals(4, cslc.getNumUMIs());

		cslc = likelihoodCollection.getLikelihoodCollection("TTGCCTTACGCG");
		Assert.assertEquals(1, cslc.getNumSNPs());
		Assert.assertEquals(3, cslc.getNumUMIs());

	}

	@Test(enabled=false)
	public void testMemoryUsage () {
		List<String> barcodes = new ArrayList<>();
		barcodes.add("ATCAGGGACAGA");
		int editDistance=1;

		SampleGenotypeProbabilitiesIterator iter = prepIterFromFile(barcodes, editDistance);
		SampleGenotypeProbabilities p = iter.next();

		int numDonors = 150;
		int numCellBarcodes = 200000;
		int numSNPs = 200;
		char [] alleles = {'A', 'G'};
		Random random = new Random();

		List<String> donors = IntStream.range(1, numDonors+1).mapToObj(x -> RandomStringUtils.random(16, false, true)).collect(Collectors.toList());
		List<String> cellBarcodes = IntStream.range(1, numCellBarcodes+1).mapToObj(x -> RandomStringUtils.random(12, true, false)).collect(Collectors.toList());

		CellCollectionSampleLikelihoodCollection likelihoodCollection = new CellCollectionSampleLikelihoodCollection(donors);

		for (int s=0; s<numSNPs; s++) {
			if (s%1==0) System.out.println("SNP ["+ s +"|" + numSNPs +"]");
			for (int i=0; i<cellBarcodes.size(); i++) {
				String cellBarcode = cellBarcodes.get(i);
				SampleGenotypeProbabilities p2 = getPileUpWithNewCellBarcodeName(p, cellBarcode);
				for (int j=0; j<donors.size(); j++) {
					String sampleName = donors.get(j);
					char a1 = alleles[random.nextInt(alleles.length)];
					char a2 = alleles[random.nextInt(alleles.length)];
					likelihoodCollection.updatelikelihoods(p2, Collections.singletonList(sampleName), a1, a2, null, null);
				}
			} 
			System.gc();
		}
		Map<String, Double> result = likelihoodCollection.getFDRCorrectedPvalues();
		Assert.assertNotNull(result);

		// System.gc();
	    Runtime rt = Runtime.getRuntime();
	    long usedMB = (rt.totalMemory() - rt.freeMemory()) / 1024 / 1024;
	    System.out.println("Num SNPs [" +numSNPs +"] num donors [" + numDonors +"] num cells[" + numCellBarcodes+"] memory usage " + usedMB + "Mb");


	}

	private SampleGenotypeProbabilities getPileUpWithNewCellBarcodeName (final SampleGenotypeProbabilities p, final String cellBarcode) {
		SampleGenotypeProbabilities result = new SampleGenotypeProbabilities(p.getSNPInterval(), cellBarcode);
		for (SNPUMIBasePileup pile: p.getBackingPileups()) {
			SNPUMIBasePileup pile2 = new SNPUMIBasePileup(pile.getSNPInterval(), pile.getGene(), result.getCell(), pile.getMolecularBarcode());
			pile2.setBasesAndQualities(pile.getBases(), pile.getQualities());
			result.add(pile2);
		}
		result.toString();



		return result;
	}

	@DataProvider(name = "addSnpModes")
	public Object[][] addSnpModes() {
		final List<Object[]> modes = new ArrayList<>();
		for (final boolean reordered : new boolean[]{false, true})
			for (final boolean contamination : new boolean[]{false, true})
				for (final boolean applyMissing : new boolean[]{false, true})
					modes.add(new Object[]{contamination, applyMissing, reordered});
		return modes.toArray(new Object[0][]);
	}

	/**
	 * addSnp must give exactly the same likelihoods (bit for bit), global penalties, SNP and UMI counts and cell order as the
	 * step by step updates it replaces, with a fixed error rate or with contamination and minor allele frequencies,
	 * and with and without applying the missing-data likelihood to the donors without a genotype.
	 */
	@Test(dataProvider = "addSnpModes")
	public void testAddSnpMatchesStepByStepUpdates(final boolean contamination, final boolean applyMissing, final boolean genotypesReordered) {
		final List<String> barcodes = Arrays.asList("ATCAGGGACAGA", "TTGCCTTACGCG");
		final Map<Interval, List<SampleGenotypeProbabilities>> pileupsBySnp = new LinkedHashMap<>();
		final SampleGenotypeProbabilitiesIterator iter = prepIterFromFile(barcodes, 1);
		while (iter.hasNext()) {
			final SampleGenotypeProbabilities p = iter.next();
			pileupsBySnp.computeIfAbsent(p.getSNPInterval(), i -> new ArrayList<>()).add(p);
		}
		Assert.assertFalse(pileupsBySnp.isEmpty());

		final List<String> donors = Arrays.asList("d1", "d2", "d3", "d4", "d5");
		final Map<String, Double> cellContamination = new HashMap<>();
		cellContamination.put("ATCAGGGACAGA", 0.05);
		cellContamination.put("TTGCCTTACGCG", 0.1);
		final Map<Interval, Double> maf = new HashMap<>();
		for (final Interval i : pileupsBySnp.keySet())
			maf.put(i, 0.3);
		final CellCollectionSampleLikelihoodCollection expected = contamination
				? new CellCollectionSampleLikelihoodCollection(cellContamination, maf, donors)
				: new CellCollectionSampleLikelihoodCollection(0.1, null, donors);
		final CellCollectionSampleLikelihoodCollection actual = contamination
				? new CellCollectionSampleLikelihoodCollection(cellContamination, maf, donors)
				: new CellCollectionSampleLikelihoodCollection(0.1, null, donors);

		// d1,d2 are A/A, d3 is A/G, d4 is G/A, d5 has no genotype.
		final List<String> homRef = Arrays.asList("d1", "d2");
		final List<String> het = Arrays.asList("d3");
		final List<String> hetReversed = Arrays.asList("d4");
		final List<String> notObserved = Arrays.asList("d5");
		final Allele ref = Allele.create("A", true);
		final Allele alt = Allele.create("G", false);
		final List<Genotype> genotypes = new ArrayList<>(Arrays.asList(
				new GenotypeBuilder("d1", Arrays.asList(ref, ref)).GQ(99).make(),
				new GenotypeBuilder("d2", Arrays.asList(ref, ref)).GQ(99).make(),
				new GenotypeBuilder("d3", Arrays.asList(ref, alt)).GQ(99).make(),
				new GenotypeBuilder("d4", Arrays.asList(alt, ref)).GQ(99).make(),
				new GenotypeBuilder("d5", Arrays.asList(Allele.NO_CALL, Allele.NO_CALL)).make()));
		// the genotypes need not be in the order of the donors
		if (genotypesReordered)
			Collections.rotate(genotypes, 2);
		final VariantContext vc = new VariantContextBuilder("test", "1", 100, 100, Arrays.asList(ref, alt)).genotypes(genotypes).make();

		for (final List<SampleGenotypeProbabilities> pileups : pileupsBySnp.values()) {
			for (final SampleGenotypeProbabilities p : pileups) {
				expected.updatelikelihoods(p, homRef, 'A', 'A', null, 'A');
			}
			for (final SampleGenotypeProbabilities p : pileups)
				expected.updatelikelihoods(p, het, 'A', 'G', null, 'A');
			for (final SampleGenotypeProbabilities p : pileups)
				expected.updatelikelihoods(p, hetReversed, 'G', 'A', null, 'A');
			for (final SampleGenotypeProbabilities p : pileups)
				expected.updateNumObservations(p);
			for (final SampleGenotypeProbabilities p : pileups) {
				final double missing = expected.getMissingLikelihood(p, 'A', 'G', 2, 2, 0, null);
				expected.incrementGlobalPenaltyAllDonors(p, missing);
				if (applyMissing)
					expected.applyMissingLikelihoodToDonors(p, missing, notObserved);
			}
			actual.addSnp(pileups, vc, 0, applyMissing);
		}

		Assert.assertEquals(new ArrayList<>(actual.getCellBarcodes()), new ArrayList<>(expected.getCellBarcodes()));
		Assert.assertEquals(actual.getCellBarcodes().size(), barcodes.size());
		for (final String cell : expected.getCellBarcodes()) {
			final CellSampleLikelihoodCollection e = expected.getLikelihoodCollection(cell);
			final CellSampleLikelihoodCollection a = actual.getLikelihoodCollection(cell);
			Assert.assertEquals(a.getNumSNPs(), e.getNumSNPs());
			Assert.assertEquals(a.getNumUMIs(), e.getNumUMIs());
			Assert.assertEquals(Double.doubleToLongBits(a.getGlobalPenaltyScore()), Double.doubleToLongBits(e.getGlobalPenaltyScore()));
			for (final String donor : donors)
				Assert.assertEquals(Double.doubleToLongBits(a.getLoglikelihood(donor)), Double.doubleToLongBits(e.getLoglikelihood(donor)),
						"cell " + cell + " donor " + donor);
		}
	}

	/**
	 * SNPs added to several partial collections, in turn, and then added together give the same cells, in the same order,
	 * as adding all of them to one collection.  The sums are made in a different order, so they are only close.
	 */
	@Test
	public void testAddPartialsMatchesSingleCollection() {
		final List<String> barcodes = Arrays.asList("ATCAGGGACAGA", "TTGCCTTACGCG");
		final List<List<SampleGenotypeProbabilities>> pileupsBySnp = new ArrayList<>(pileupsBySnp(barcodes).values());
		final List<String> donors = Arrays.asList("d1", "d2", "d3");
		final Allele ref = Allele.create("A", true);
		final Allele alt = Allele.create("G", false);
		final VariantContext vc = new VariantContextBuilder("test", "1", 100, 100, Arrays.asList(ref, alt)).genotypes(
				new GenotypeBuilder("d1", Arrays.asList(ref, ref)).GQ(99).make(),
				new GenotypeBuilder("d2", Arrays.asList(ref, alt)).GQ(99).make(),
				new GenotypeBuilder("d3", Arrays.asList(Allele.NO_CALL, Allele.NO_CALL)).make()).make();

		final CellCollectionSampleLikelihoodCollection expected = new CellCollectionSampleLikelihoodCollection(0.1, null, donors);
		final CellCollectionSampleLikelihoodCollection actual = new CellCollectionSampleLikelihoodCollection(0.1, null, donors);
		final List<CellCollectionSampleLikelihoodCollection> partials = new ArrayList<>();
		for (int i = 0; i < 3; i++)
			partials.add(actual.newEmptyPartial());
		final Set<String> cellsInOrder = new LinkedHashSet<>();
		for (int i = 0; i < pileupsBySnp.size(); i++) {
			expected.addSnp(pileupsBySnp.get(i), vc, 0, true);
			partials.get(i % partials.size()).addSnp(pileupsBySnp.get(i), vc, 0, true);
			pileupsBySnp.get(i).forEach(p -> cellsInOrder.add(p.getCell()));
		}
		actual.addPartials(partials, cellsInOrder);

		Assert.assertEquals(new ArrayList<>(actual.getCellBarcodes()), new ArrayList<>(expected.getCellBarcodes()));
		Assert.assertEquals(actual.getCellBarcodes().size(), barcodes.size());
		for (final String cell : expected.getCellBarcodes()) {
			final CellSampleLikelihoodCollection e = expected.getLikelihoodCollection(cell);
			final CellSampleLikelihoodCollection a = actual.getLikelihoodCollection(cell);
			Assert.assertEquals(a.getNumSNPs(), e.getNumSNPs());
			Assert.assertEquals(a.getNumUMIs(), e.getNumUMIs());
			Assert.assertEquals(a.getGlobalPenaltyScore(), e.getGlobalPenaltyScore(), 1e-9);
			for (final String donor : donors)
				Assert.assertEquals(a.getLoglikelihood(donor), e.getLoglikelihood(donor), 1e-9);
		}
	}

	private Map<Interval, List<SampleGenotypeProbabilities>> pileupsBySnp(final List<String> barcodes) {
		final Map<Interval, List<SampleGenotypeProbabilities>> result = new LinkedHashMap<>();
		final SampleGenotypeProbabilitiesIterator iter = prepIterFromFile(barcodes, 1);
		while (iter.hasNext()) {
			final SampleGenotypeProbabilities p = iter.next();
			result.computeIfAbsent(p.getSNPInterval(), i -> new ArrayList<>()).add(p);
		}
		return result;
	}

	private SampleGenotypeProbabilitiesIterator prepIterFromFile (final List<String> barcodes, final int editDistance) {
		IntervalList snpIntervals = IntervalList.fromFile(snpIntervalsFile);
		
		// set all genotype qualities to missing.
		Map<Interval,Double>meanGenotypeQuality =new HashMap<>();
		for (Interval i: snpIntervals.getIntervals())
			meanGenotypeQuality.put(i,-1d);
		
		
		SNPUMIBasePileupIterator sbpi = new SNPUMIBasePileupIterator(
				new SamHeaderAndIterator(this.INPUT_BAM), snpIntervals, GENE_NAME_TAG, GENE_STRAND_TAG, GENE_FUNCTION_TAG,
				LOCUS_FUNCTION_LIST, STRAND_STRATEGY, FUNCTION_STRATEGY, cellBarcodeTag,
				molBCTag, snpTag, "XF", readMQ, true, barcodes, meanGenotypeQuality, SortOrder.SNP_CELL);

		boolean flag = sbpi.hasNext();
		final SAMSequenceDictionary dict = snpIntervals.getHeader().getSequenceDictionary();
		SampleGenotypeProbabilitiesIterator result = new SampleGenotypeProbabilitiesIterator(sbpi, dict, editDistance);
		return result;
	}

	
	/*  Disabled test as functionality is unused and disabled.
	@Test
	public void testAggregationStyle() {
		List<String> barcodes = new ArrayList<>();
		barcodes.add("ATCAGGGACAGA");
		barcodes.add("TTGCCTTACGCG");
		int editDistance=1;

		SampleGenotypeProbabilitiesIterator iter = prepIterFromFile(barcodes, editDistance);
		List<String> samples = Collections.EMPTY_LIST;
		
		CellCollectionSampleLikelihoodCollection likelihoodCollection = new CellCollectionSampleLikelihoodCollection(samples);

		while (iter.hasNext()) {
			CellCollectionSampleLikelihoodCollection current = new CellCollectionSampleLikelihoodCollection(samples);
			SampleGenotypeProbabilities p = iter.next();
			current.updateNumObservations(p);
			likelihoodCollection.add(current);
		}
		// snp [HUMAN_1:76227022-76227022	+	HUMAN_1:76227022] cell [ATCAGGGACAGA] [G, A, G, A] [37, 8, 32, 8]
		// snp [HUMAN_1:76227022-76227022	+	HUMAN_1:76227022] cell [TTGCCTTACGCG] [G, A, A] [34, 37, 18]

		CellSampleLikelihoodCollection cslc = likelihoodCollection.getLikelihoodCollection("ATCAGGGACAGA");
		Assert.assertEquals(1, cslc.getNumSNPs());
		Assert.assertEquals(4, cslc.getNumUMIs());

		cslc = likelihoodCollection.getLikelihoodCollection("TTGCCTTACGCG");
		Assert.assertEquals(1, cslc.getNumSNPs());
		Assert.assertEquals(3, cslc.getNumUMIs());


	}
	*/

}
