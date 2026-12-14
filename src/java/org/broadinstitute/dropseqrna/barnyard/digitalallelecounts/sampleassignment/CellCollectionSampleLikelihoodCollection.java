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

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.HashMap;
import java.util.Iterator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.broadinstitute.dropseqrna.utils.statistics.FDR;
import org.broadinstitute.dropseqrna.vcftools.filters.GenotypeGQFilter;

import com.google.common.collect.ImmutableMap;

import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.StringUtil;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.GenotypeType;
import picard.util.TabbedInputParser;

/**
 * A collection of CellSampleLikelihoodCollection objects for a single variant position.
 * @author nemesh
 *
 */
public class CellCollectionSampleLikelihoodCollection {
	// the key is the cell ID, the value is the collection of likelihoods to samples.
	private final Map<String, CellSampleLikelihoodCollection> map;
	
	// this may be null.
	private final Double fixedGenotypeErrorRate;
	
	// this may be null.
	final Double maximumObservationProbability;
	
	// Map of the donor name to the position of that donor name in the list.  Shared by all CellSampleListlihoodCollection objects.
	private final ImmutableMap<String, Integer> sampleIndexMap;
	private final  Map<String,Double> cellContaminationMap;
	private final Map<Interval, Double> variantMinorAlleleFrequency;	
	private static GenotypeType [] genotypeModels = {GenotypeType.HOM_REF, GenotypeType.HET, GenotypeType.HOM_VAR};
	private static final List<GenotypeType> GENOTYPE_MODELS = Arrays.asList(genotypeModels);

	
	public CellCollectionSampleLikelihoodCollection(List<String> sampleList) {
		this((Double)null, (Double) null, sampleList);
	}

	/**
	 * Build a collection that holds one or more cells, and the likelihood of the cell's genotype data having come from one or more donors.
	 * @param fixedGenotypeErrorRate Instead of using the base qualities to compute likelihoods, used a fixed error rate instead.
	 * if set to null, ignore this parameter and use the base error rates.
	 * @param maximumObservationProbability Cap the maximum error penalty at this number.
	 */
	public CellCollectionSampleLikelihoodCollection(final Double fixedGenotypeErrorRate, final Double maximumObservationProbability, List<String> sampleList) {
		map = new HashMap<>();
		this.fixedGenotypeErrorRate=fixedGenotypeErrorRate;
		this.maximumObservationProbability=maximumObservationProbability;
		this.variantMinorAlleleFrequency=null;
		this.cellContaminationMap=null;
		// build the map of the sample list to the positions, retaining order.
		LinkedHashMap<String, Integer> sampleIndexMap = new LinkedHashMap<>();
		for (int i=0; i<sampleList.size(); i++) {
			sampleIndexMap.put(sampleList.get(i), i);
		}
		this.sampleIndexMap=ImmutableMap.copyOf(sampleIndexMap);		
	}
	
	/**
	 * Build a collection that holds one or more cells, and the likelihood of the cell's genotype data having come from one or more donors.
	 * @param fixedGenotypeErrorRate Instead of using the base qualities to compute likelihoods, used a fixed error rate instead.
	 * if set to null, ignore this parameter and use the base error rates.
	 * @param maximumObservationProbability Cap the maximum error penalty at this number.
	 */
	public CellCollectionSampleLikelihoodCollection(final Map<String,Double> cellContaminationMap, Map<Interval, Double> variantMinorAlleleFrequency, List<String> sampleList) {
		map = new HashMap<>();
		this.fixedGenotypeErrorRate=null;
		this.maximumObservationProbability=null;
		this.variantMinorAlleleFrequency=variantMinorAlleleFrequency;
		this.cellContaminationMap=cellContaminationMap;
		// build the map of the sample list to the positions, retaining order.
		LinkedHashMap<String, Integer> sampleIndexMap = new LinkedHashMap<>();
		for (int i=0; i<sampleList.size(); i++) {
			sampleIndexMap.put(sampleList.get(i), i);
		}
		this.sampleIndexMap=ImmutableMap.copyOf(sampleIndexMap);				
	}
	
	// An empty collection with the same settings and donors, for a worker that gathers part of the data.
	private CellCollectionSampleLikelihoodCollection(final CellCollectionSampleLikelihoodCollection template) {
		this.map = new HashMap<>();
		this.fixedGenotypeErrorRate = template.fixedGenotypeErrorRate;
		this.maximumObservationProbability = template.maximumObservationProbability;
		this.variantMinorAlleleFrequency = template.variantMinorAlleleFrequency;
		this.cellContaminationMap = template.cellContaminationMap;
		this.sampleIndexMap = template.sampleIndexMap;
	}

	/**
	 * @return an empty collection with the same settings and donors as this one.  The contamination and allele frequency
	 * maps are shared, and only read.
	 */
	CellCollectionSampleLikelihoodCollection newEmptyPartial() {
		return new CellCollectionSampleLikelihoodCollection(this);
	}

	/**
	 * Adds the data gathered by partial collections (made by {@link #newEmptyPartial}) into this collection, which should be empty.
	 * Each cell's data is added in the order of the partials, so the result only depends on that order.
	 *
	 * @param partials the collections to add
	 * @param cellsInOrder every cell of the partials, in the order the cells were first seen.  The cells of this collection
	 * are added in this order, which sets the order of {@link #getCellBarcodes()}.
	 */
	void addPartials(final List<CellCollectionSampleLikelihoodCollection> partials, final Collection<String> cellsInOrder) {
		for (final String cellBarcode : cellsInOrder) {
			final CellSampleLikelihoodCollection merged = buildCellSampleLikelihoodCollection(cellBarcode);
			for (final CellCollectionSampleLikelihoodCollection partial : partials) {
				final CellSampleLikelihoodCollection c = partial.map.get(cellBarcode);
				if (c != null)
					merged.add(c);
			}
			this.map.put(cellBarcode, merged);
		}
	}

	/**
	 * If a contamination score was set for this cell, return it, else return null
	 * @param cellBarcode The cell barcode to query.
	 * @return The contamination score, or null
	 */
	public Double getContamination (String cellBarcode) {
		if (this.cellContaminationMap==null) return (null);
		return (this.cellContaminationMap.get(cellBarcode));
	}
	
	public boolean hasContamination () {
		if (this.cellContaminationMap==null) return (false);
		return !this.cellContaminationMap.isEmpty();
	}
	
	
	// Constructors purely for testing Object.  
	CellSampleLikelihoodCollection buildCellSampleLikelihoodCollection (final String cellBarcode) {
		return (new CellSampleLikelihoodCollection(cellBarcode, 0, 0, 0d, this.sampleIndexMap));
	}
	
	CellSampleLikelihoodCollection buildCellSampleLikelihoodCollection (final String cellBarcode, final int numSNPs, final int numUMIs, final double globalLikelihoodScore) {
		return (new CellSampleLikelihoodCollection(cellBarcode, numSNPs, numUMIs, globalLikelihoodScore, this.sampleIndexMap));
	}
	
	/**
	 * Merges a CellCollectionSampleLikelihoodCollection into this obect. 
	 * @param other Another CellCollectionSampleLikelihoodCollection object.
	 */
	/*  This functionality is disabled as it is unused.
	public void add (final CellCollectionSampleLikelihoodCollection other) {
		if (this.fixedGenotypeErrorRate!=other.fixedGenotypeErrorRate)
			throw new IllegalArgumentException("Added a collection in with a different fixed error rate.");
		for (String cellBarcode: other.getCellBarcodes()) {
			CellSampleLikelihoodCollection c = this.getLikelihoodCollection(cellBarcode);
			if (c==null)
				c = other.getLikelihoodCollection(cellBarcode);
			else
				c.add(other.getLikelihoodCollection(cellBarcode));
			this.map.put(cellBarcode, c);
		}
	}
	*/
	
	/**
	 * Add a CellSampleLikelihoodCollection to this collection.
	 * @param data
	 */
	void add (final CellSampleLikelihoodCollection data) {
		this.map.put(data.getCellBarcode(), data);
	}		

	/**
	 * Get the set of samples from the VCF represented anywhere in the data.
	 * @return
	 */
		
	/**
	 * Update the number of SNPs and UMIs observed for the cell captured by the pileup.
	 * Call this for each cell/snp pairing.
	 * @param p
	 */
	public void updateNumObservations(final SampleGenotypeProbabilities p) {
		String cellBarcode = p.getCell();
		CellSampleLikelihoodCollection c = this.map.get(cellBarcode);
		if (c==null)
			c=new CellSampleLikelihoodCollection(cellBarcode, 0, 0, 0, this.sampleIndexMap);
		int numUMIs = p.getBackingPileups().size();
		c.incrementNumSNPs(1);
		c.incrementNumUMIs(numUMIs);
		// this should be part of the null check.
		this.map.put(cellBarcode, c);
	}
						
		
	
	/**
	 * For a pileup of reads on a cell/snp and a sample with two allele calls (ie: a genotype)
	 * update the likelihood that the cell should be assigned to the sample.
	 * 
	 * 
	 * @param p A pileup of observations at a SNP for a single cell.
	 * @param samples The samples being updated
	 * @param alleleOne The first allele of the SNP for the sample
	 * @param alleleTwo The second allele of the SNP for the sample
	 * @param genotypeProbability The probability of the genotype.  Can be set to null to not consider.
	 * @param referenceAllele The reference allele for this variant in the population. (Optional, set null to ignore).
	 */
	public void updatelikelihoods (final SampleGenotypeProbabilities p, final Collection<String> samples,
								   final char alleleOne, final char alleleTwo, final Double genotypeProbability, final Character referenceAllele) {
		Double maf = CellAssignmentUtils.getNullableValue(this.variantMinorAlleleFrequency, p.getSNPInterval());
		Double contamination = CellAssignmentUtils.getNullableValue(this.cellContaminationMap, p.getCell());
		double logLikelihood = p.getLogLikelihood(alleleOne, alleleTwo, this.fixedGenotypeErrorRate, genotypeProbability, this.maximumObservationProbability, referenceAllele, maf, contamination);
		updatelikelihoods(p, samples, logLikelihood);
	}
		
	private void updatelikelihoods(final SampleGenotypeProbabilities p, final Collection<String> samples, double logLikelihood) {
		String cellBarcode = p.getCell();		
		final CellSampleLikelihoodCollection c = this.map.computeIfAbsent(cellBarcode, s ->
			new CellSampleLikelihoodCollection(cellBarcode, 0, 0, 0, this.sampleIndexMap)
		);
		samples.forEach(sample -> c.addLikelihood(sample, logLikelihood));
	}
	
	
	/**
	 * Updates every cell that has one or more UMIs at this variant, using the genotypes of the variant's samples (the donors).
	 * Donors with the same pair of alleles are updated together.  The population-wide likelihood of the data is added to the
	 * global penalty score of each cell, and optionally applied to the donors without a usable genotype.
	 *
	 * @param pileups the pileups of all the cells that have data at this variant
	 * @param vc the variant, holding only the donors to consider
	 * @param gqThreshold donors whose genotype is uncalled or has a lower genotype quality have no usable genotype
	 * @param applyMissingToDonors apply the missing-data likelihood to the donors without a usable genotype
	 */
	void addSnp(final List<SampleGenotypeProbabilities> pileups, final VariantContext vc, final int gqThreshold,
			final boolean applyMissingToDonors) {
		addSnp(pileups, new SnpGenotypes(vc, gqThreshold), applyMissingToDonors);
	}

	/**
	 * What one SNP says about the donors, which is the same for every cell: the donors grouped by their ordered pair of
	 * alleles, the counts of donors per genotype that define the population model, and the donors without a usable genotype.
	 * Prepared once per SNP, and used by {@link #addSnp} for every cell.
	 */
	private static final class SnpGenotypes {
		/** The donors that have this ordered pair of alleles as their genotype. */
		private record DonorGroup(char alleleOne, char alleleTwo, List<String> donors) { }

		private final char refAllele;
		private final Character refAlleleBoxed;
		private final char altAllele;
		private final List<Double> mixture;
		private final List<DonorGroup> groups = new ArrayList<>();
		private final List<String> samplesNotObserved = new ArrayList<>();

		SnpGenotypes(final VariantContext vc, final int gqThreshold) {
			this.refAllele = StringUtil.byteToChar(vc.getReference().getBases()[0]);
			this.refAlleleBoxed = refAllele;
			this.altAllele = CellAssignmentUtils.getAltAllele(vc);
			int homRefCount = 0;
			int hetCount = 0;
			int homVarCount = 0;
			for (final Genotype g : vc.getGenotypes()) {
				if (GenotypeGQFilter.filterOut(g, gqThreshold, true)) {
					samplesNotObserved.add(g.getSampleName());
					continue;
				}
				switch (g.getType()) {
					case HOM_REF -> homRefCount++;
					case HET -> hetCount++;
					case HOM_VAR -> homVarCount++;
					default -> { }
				}
				addDonor(StringUtil.byteToChar(g.getAllele(0).getBases()[0]), StringUtil.byteToChar(g.getAllele(1).getBases()[0]),
						g.getSampleName());
			}
			this.mixture = Arrays.asList(Double.valueOf(homRefCount), Double.valueOf(hetCount), Double.valueOf(homVarCount));
		}

		// The order of the alleles matters to the likelihood of a het donor, so A/G and G/A are different groups.
		// A SNP has only a few distinct pairs, so a scan is cheap.
		private void addDonor(final char alleleOne, final char alleleTwo, final String donor) {
			for (final DonorGroup group : groups) {
				if (group.alleleOne == alleleOne && group.alleleTwo == alleleTwo) {
					group.donors.add(donor);
					return;
				}
			}
			final List<String> donors = new ArrayList<>();
			donors.add(donor);
			groups.add(new DonorGroup(alleleOne, alleleTwo, donors));
		}
	}

	/**
	 * Update the likelihoods of every cell that has data at one SNP: the likelihood of each donor group's genotype, the
	 * number of SNPs and UMIs observed, and the population-wide likelihood of the data, which is also the likelihood of
	 * donors without a genotype when requested.  The cell is looked up once, and the values that are the same for every
	 * cell are computed once.
	 * @param pileups the observations at the SNP, one per cell.  All of them must be for the same SNP.
	 * @param snp what the SNP says about the donors
	 * @param applyMissingToDonors if true, the population-wide likelihood is also the likelihood of the donors without a genotype
	 */
	private void addSnp(final List<SampleGenotypeProbabilities> pileups, final SnpGenotypes snp, final boolean applyMissingToDonors) {
		if (pileups.isEmpty())
			return;
		final Interval snpInterval = pileups.get(0).getSNPInterval();
		final Double maf = CellAssignmentUtils.getNullableValue(this.variantMinorAlleleFrequency, snpInterval);
		for (final SampleGenotypeProbabilities p : pileups) {
			if (!p.getSNPInterval().equals(snpInterval))
				throw new IllegalArgumentException("Pileups at different SNPs: " + snpInterval + " and " + p.getSNPInterval());
			final String cellBarcode = p.getCell();
			final CellSampleLikelihoodCollection c = this.map.computeIfAbsent(cellBarcode, s ->
				new CellSampleLikelihoodCollection(cellBarcode, 0, 0, 0, this.sampleIndexMap));
			final Double contamination = CellAssignmentUtils.getNullableValue(this.cellContaminationMap, cellBarcode);
			for (final SnpGenotypes.DonorGroup group : snp.groups) {
				final double logLikelihood = p.getLogLikelihood(group.alleleOne(), group.alleleTwo(), this.fixedGenotypeErrorRate, null,
						this.maximumObservationProbability, snp.refAlleleBoxed, maf, contamination);
				for (final String donor : group.donors())
					c.addLikelihood(donor, logLikelihood);
			}
			c.incrementNumSNPs(1);
			c.incrementNumUMIs(p.getBackingPileups().size());
			final double missingLikelihood = p.getLogLikelihoodMissingData(snp.refAllele, snp.altAllele, GENOTYPE_MODELS, snp.mixture,
					this.fixedGenotypeErrorRate, null, this.maximumObservationProbability, maf, contamination);
			c.addGlobalPenalty(missingLikelihood);
			if (applyMissingToDonors)
				for (final String donor : snp.samplesNotObserved)
					c.addLikelihood(donor, missingLikelihood);
		}
	}

	/**
	 * Update the likelihoods for this SNP for samples that do not have this genotype set.
	 * To do this, create a blended model of the population of known genotypes to calculate a new genotype probability.
	 * Apply this likelihood to each unknown sample.
	 * @param p the pileup of read observations to process.
	 * @param refAllele the reference allele for this variant
	 * @param altAllele the alternate allele for this variant
	 * @param homRefCount how many homozygous reference donors were observed for this variant
	 * @param hetCount how many heterozygous donors were observed for this variant
	 * @param altCount how many homozygous alternate donors were observed for this variant
	 * @param samples the list of missing samples.
	 * @param genotypeProbability The probability of the genotype, between 0 and 1 inclusive.  Can be set to null to ignore.
	 */
//	
//	public void updateMissingLikelihoods (final SampleGenotypeProbabilities p, final char refAllele, final char altAllele, final int homRefCount, final int hetCount, final int homVarCount, 
//			final Collection<String> samples, final Double genotypeProbability) {
//		double logLikelihood = getMissingLikelihood(p, refAllele, altAllele, homRefCount, hetCount, homVarCount, genotypeProbability);
//		applyMissingLikelihoodToDonors(p, logLikelihood, samples);				
//	}
//		
	
	/**
	 * Update the likelihoods for this SNP for samples that do not have this genotype set.
	 * To do this, create a blended model of the population of known genotypes to calculate a new genotype probability.
	 * Apply this likelihood to each unknown sample.
	 * @param p the pileup of read observations to process.
	 * @param logLikelihood the missing data penalty score to apply to all samples.
	 * @param samples the list of missing samples.
	 * 
	 */
	public void applyMissingLikelihoodToDonors (final SampleGenotypeProbabilities p, double logLikelihood, final Collection<String> samples) {
		String cellBarcode = p.getCell();
		CellSampleLikelihoodCollection c = this.map.get(cellBarcode);
		if (c==null) {
			c=new CellSampleLikelihoodCollection(cellBarcode, 0, 0, 0, this.sampleIndexMap);
			this.map.put(cellBarcode, c);
		}
		for (String sample: samples)
			c.addLikelihood(sample, logLikelihood);
	}
	
	/**
	 * For each cell/SNP, increase the global likelihood penalty score.
	 * @param p the pileup of read observations to process.
	 * @param logLikelihood the missing data penalty score
	 */
	public void incrementGlobalPenaltyAllDonors(final SampleGenotypeProbabilities p, double logLikelihood) {
		String cellBarcode = p.getCell();
		CellSampleLikelihoodCollection c = this.map.get(cellBarcode);
		if (c==null) {
			c=new CellSampleLikelihoodCollection(cellBarcode, 0, 0, 0, this.sampleIndexMap);
			this.map.put(cellBarcode, c);
		}
		c.addGlobalPenalty(logLikelihood);		
	}
	
	/**
	 * Create a blended model of the population of known genotypes to calculate a new genotype probability.
	 * @param p the pileup of read observations to process.
	 * @param alleleOne The first allele of the SNP for the sample
	 * @param alleleTwo The second allele of the SNP for the sample
	 * @param homRefCount how many homozygous reference donors were observed for this variant
	 * @param hetCount how many heterozygous donors were observed for this variant
	 * @param altCount how many homozygous alternate donors were observed for this variant
	 * @param genotypeProbability The probability of the genotype, between 0 and 1 inclusive.  Can be set to null to ignore.
	 * @param minorAlleleFrequency The minor allele frequency in the population. Optional. Set null to ignore.
	 * @param contamination The contamination rate in the population . Optional. Set null to ignore.
	 * @return The log likelihood of the data for the blended model. 
	 */
	public double getMissingLikelihood(final SampleGenotypeProbabilities p, final char refAllele, final char altAllele, final int homRefCount, final int hetCount, final int homVarCount, 
			final Double genotypeProbability) {
		
		Double minorAlleleFrequency = CellAssignmentUtils.getNullableValue(this.variantMinorAlleleFrequency, p.getSNPInterval());
		Double contamination = CellAssignmentUtils.getNullableValue(this.cellContaminationMap, p.getCell());
		List<GenotypeType> genotypes  = GENOTYPE_MODELS;
		List<Double> mixture = Arrays.asList(Double.valueOf(homRefCount), Double.valueOf(hetCount), Double.valueOf(homVarCount));
		double logLikelihood = p.getLogLikelihoodMissingData(refAllele, altAllele, genotypes, mixture, this.fixedGenotypeErrorRate, genotypeProbability, this.maximumObservationProbability, minorAlleleFrequency, contamination);
		return logLikelihood;
	}

	/**
	 * Get a set of cell barcodes contained in this dataset.
	 * @return
	 */
	public Set<String> getCellBarcodes () {
		return this.map.keySet();
	}

    /**
     * Get sample list contained in this dataset.
     * @return List of samples
     */
    public List<String> getSamples() {
        return new ArrayList<String>(this.sampleIndexMap.keySet());
    }

	public CellSampleLikelihoodCollection getLikelihoodCollection (final String cellBarcode) {
		return this.map.get(cellBarcode);
	}
		
	/**
	 * After all data has been added (so you have the best donor per cell), correct the collection of donors pvalues by FDR.
	 * Return a map of each cell ID to the FDR corrected pvalue.
	 */
	public Map<String, Double> getFDRCorrectedPvalues () {
		Iterator<String>cellBCs=this.map.keySet().iterator();
		double [] pvalues = new double [this.map.size()];

		for (int i=0; i<pvalues.length; i++) {
			String cellBC=cellBCs.next();
			CellSampleLikelihoodCollection c = this.map.get(cellBC);
			pvalues[i] = c.getBestSampleAssignment().getOneMinusPvalue();
		}
		double [] fdrCorrectedPvalues = FDR.bhAdjustment(pvalues);

		cellBCs=this.map.keySet().iterator();
		Map<String, Double> result = new HashMap<>();
		for (int i=0; i<pvalues.length; i++) {
			String cellBC=cellBCs.next();
			result.put(cellBC, fdrCorrectedPvalues[i]);
		}
		return result;

	}

	public static CellCollectionSampleLikelihoodCollection parseFile(final File data) {
		
		TabbedInputParser parser = new TabbedInputParser(false, data);
		Iterator<String [] > iter = parser.iterator();
		String [] header =iter.next();
		// the expectation is that the first sample starts after either the bestSample or the trueSample column.
		int indexSampleStart=getIndexOfFirstSample(header);

		// test if there is a global likelihood score in the header.
		int palIdx=Arrays.asList(header).indexOf("population_average_likelihood");
		
		String [] samples = Arrays.copyOfRange(header, indexSampleStart,  header.length);		
		CellCollectionSampleLikelihoodCollection result = new CellCollectionSampleLikelihoodCollection(Arrays.asList(samples));
		// parse each line into a CellSampleLikelihoodCollection object.
		while (iter.hasNext()) {
			String [] line = iter.next();
			double pal = 0;
			if (palIdx!=-1) pal=Double.parseDouble(line[palIdx]);
			CellSampleLikelihoodCollection o = result.buildCellSampleLikelihoodCollection(line[0],Integer.parseInt(line[1]), Integer.parseInt(line[2]), pal);
			String [] likes = Arrays.copyOfRange(line, indexSampleStart,  line.length);
			for (int i=0; i<likes.length; i++) {
				String sample = samples[i];
				double logLikelihood = Double.parseDouble(likes[i]);
				o.addLikelihood(sample, logLikelihood);
			}
			result.add(o);

		}

		parser.close();

		return result;
	}

	private static int getIndexOfFirstSample (final String [] header) {
		// any one of these can be the last column before the samples, depending on file versioning and if it's positive control data.
		List<String> lastColumn = Arrays.asList("bestSample", "trueSample", "median_likelihood", "population_average_likelihood");
		
		int index =-1;
		for (int i=0; i<header.length; i++) {
			String column=header[i];
			if (lastColumn.contains(column)) {
				if (i>index) index=i;
			}
		}			
		return index+1;
	}
	
	
}
