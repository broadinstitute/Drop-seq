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
package org.broadinstitute.dropseqrna.vcftools;

import java.io.File;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Set;

import org.broadinstitute.dropseqrna.barnyard.ParseBarcodeFile;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.BestVariantPerPositionIterator;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SNPInfoCollection;
import org.broadinstitute.dropseqrna.utils.ObjectCounter;
import org.broadinstitute.dropseqrna.utils.TransformingIterator;
import org.broadinstitute.dropseqrna.utils.VariantContextProgressLoggerIterator;
import org.broadinstitute.dropseqrna.vcftools.filters.*;

import com.google.common.collect.Sets;

import htsjdk.samtools.util.AsyncBufferedIterator;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.Log;
import htsjdk.samtools.util.PeekableIterator;
import htsjdk.samtools.util.ProgressLogger;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.writer.Options;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.vcf.VCFHeader;

/**
 * One stop shopping for consistently getting data from VCFs.
 * @author nemesh
 *
 */
public class SampleAssignmentVCFUtils {
	
	private static final Log log = Log.getInstance(SampleAssignmentVCFUtils.class);
	/**
	 * Since we iterate through the VCF once to establish an interval list of sites to query, and then once to look at genotypes,
	 * have a 1 stop shop to set up the filtered iterator that handles all processing of VariantContext data.
	 * We require at least one sample to have a called genotype for the variant to enter the iterator.
	 * @param vcfReader The VCF file to read.
	 * @param samples A set of samples to filter on.  Can be empty to not filter samples.
	 * @param log Should a progress logger iterator be added to this iterator chain at the start?  Pass in a Log object if you want logging.
	 * @return A VCF iterator that can (optionally) reduce the number of samples in the VCF, find high quality variants, etc.
     *
	 */
	public static PeekableIterator<VariantContext> getVCFIterator (final VCFFileReader vcfReader, final List<String> samples, final boolean retainMonomorphicSNPs, final int genotypeGCThreshold, final double fractionPassing,  final List<String> ignoredChromosomes, final Log log) {
		return getVCFIterator(vcfReader.getFileHeader(), vcfReader.iterator(), samples, retainMonomorphicSNPs, genotypeGCThreshold, fractionPassing, ignoredChromosomes, log);
	}

	/**
	 * As {@link #getVCFIterator(VCFFileReader, List, boolean, int, double, List, Log)}, but filters the records
	 * from {@code records} (for example a {@link ParallelVCFReader}'s iterator over the same VCF) instead of
	 * {@code vcfReader.iterator()}.  {@code vcfHeader} (the header of the VCF that {@code records} came from) is only
	 * used to validate the samples.
	 */
	public static PeekableIterator<VariantContext> getVCFIterator (final VCFHeader vcfHeader, final Iterator<VariantContext> records, final List<String> samples, final boolean retainMonomorphicSNPs, final int genotypeGCThreshold, final double fractionPassing,  final List<String> ignoredChromosomes, final Log log) {
		Iterator<VariantContext> filteredIter=records;
		List<String> finalSamples = samples;
		// the donors the monomorphic filter looks at: the requested donors, or every donor in the VCF if none were requested.
		List<String> monomorphicSamples = vcfHeader.getSampleNamesInOrder();
		if (samples.size()>0) {
			finalSamples = validateSampleNamesInVCF(vcfHeader, samples, log);
			monomorphicSamples = finalSamples;
			if (sampleListMatchesVcf(vcfHeader, finalSamples)) finalSamples=Collections.EMPTY_LIST;
		}
		
		// filter by samples if requested AND if the samples are not the default VCF samples.  Otherwise make samples an empty list.
		// The monomorphic filter still runs over all the donors in that case.
		
		final PeekableIterator<VariantContext> vcfIterator = filterVCFIterator(filteredIter, finalSamples, monomorphicSamples, retainMonomorphicSNPs, genotypeGCThreshold, fractionPassing, ignoredChromosomes, log);
		return vcfIterator;
	}

	public static PeekableIterator<VariantContext> filterVCFIterator (final Iterator<VariantContext> iter, final List<String> samples, final boolean retainMonomorphicSNPs, final int genotypeGCThreshold, final double fractionPassing,  final List<String> ignoredChromosomes, final Log log) {
		return filterVCFIterator(iter, samples, samples, retainMonomorphicSNPs, genotypeGCThreshold, fractionPassing, ignoredChromosomes, log);
	}

	/**
	 * @param samples the donors to subset the records to.  Empty to keep all donors.
	 * @param monomorphicSamples the donors the monomorphic filter looks at.  This is separate from samples because when the requested donors are all the VCF's donors,
	 * samples is empty (no subsetting is needed) but the monomorphic filter must still run.
	 */
	public static PeekableIterator<VariantContext> filterVCFIterator (final Iterator<VariantContext> iter, final List<String> samples, final List<String> monomorphicSamples, final boolean retainMonomorphicSNPs, final int genotypeGCThreshold, final double fractionPassing,  final List<String> ignoredChromosomes, final Log log) {
		Iterator<VariantContext> filteredIter=iter;
		if (log!=null)
			filteredIter = new VariantContextProgressLoggerIterator(filteredIter, new ProgressLogger(log));
		
		// filter on chromosomes.
		filteredIter = new PeekableIterator<>(new ChromosomeVariantFilter(filteredIter, ignoredChromosomes));

		if (genotypeGCThreshold == -1) {
			log.info("Genotype Quality Filter disabled.  Enabling A/T, C/G SNP Filter to eliminate potential allele flipping variants");
			filteredIter = new FlipSNPFilter(filteredIter);
		}

		if (samples.size()>0)
			filteredIter = new VariantContextSampleTransformer (filteredIter, new HashSet<>(samples));

		// When filtering out monomorphic sites, you must be looking at multiple samples to have some allele frequency to
		// properly run the calculation.  If you only have a single donor, all sites appear monomorphic.
		if (!retainMonomorphicSNPs && monomorphicSamples.size()>1) {
			filteredIter = new MonomorphicVariantContextFilter(filteredIter, monomorphicSamples);
		}
		// filter on the variant #alleles, quality, etc.
		filteredIter = new SimpleDiploidVariantContextFilter(filteredIter, true, true, 2);
		// filter on genotype call rate
		filteredIter = new CallRateVariantContextFilter(filteredIter, genotypeGCThreshold, fractionPassing);
		
		final PeekableIterator<VariantContext> vcfIterator = new PeekableIterator<>(filteredIter);
		return vcfIterator;
	}
	
	/**
	 * Are the samples in list provided the complete list of samples in the vcfReader, and in the same order?
	 * @param vcfReader
	 * @param samples
	 * @return
	 * @deprecated use {@link #sampleListMatchesVcf(VCFHeader, List)}.  Only the header is needed.
	 */
	@Deprecated
	public static boolean sampleListMatchesVcf (final VCFFileReader vcfReader, final List<String> samples) {
		return sampleListMatchesVcf(vcfReader.getFileHeader(), samples);
	}

	/**
	 * Are the samples in list provided the complete list of samples in the VCF header, and in the same order?
	 * @param vcfHeader
	 * @param samples
	 * @return
	 */
	public static boolean sampleListMatchesVcf (final VCFHeader vcfHeader, final List<String> samples) {
		List<String> vcfSamples=vcfHeader.getSampleNamesInOrder();
		return (vcfSamples.equals(samples));
	}

	/**
	 * Scan the VCF, and build a set of SNP intervals to look at in the BAM.
	 * This filters out variants not flagged as "PASSED", variants that aren't SNPs, or variants with more than 2 alleles.
	 * The intervalList generated uses the sequence dictionary from the VCF file.
	 * This is useful as it enforces how the BAM chromosomes are later sorted when the SampleGenotypeProbabilitiesIterator is created.
	 * @param vcfFile The VCF File to parse
	 * @param samples A list of samples that will subset the VCF.  If empty use all samples in the VCF.
	 * @param retainMonomorphicSNPs If true, retain sites that do not vary in the population (as defined by samples).
	 * @param preserveIntervalNames Set to true to use the genotype site ID (via site.getID) as the interval name
	 * @param vcfWriter (Optional) write the VCF records from the iterator to this file.  Set to null to ignore.
	 * @return An intervalList of variant locations to examine in the BAM file.
	 */
	public static SNPInfoCollection getSNPInfoCollection (final File vcfFile, final List<String> samples, final boolean retainMonomorphicSNPs, final int genotypeGCThreshold, 
			final double fractionPassing, final List<String> ignoredChromosomes, final VariantContextWriter vcfWriter, final boolean preserveIntervalNames, final Log log) {
		return getSNPInfoCollection(vcfFile.toPath(), samples, retainMonomorphicSNPs, genotypeGCThreshold,
				fractionPassing, ignoredChromosomes, vcfWriter, preserveIntervalNames, log);
	}

	/**
	 * Scan the VCF, and build a set of SNP intervals to look at in the BAM.
	 * This filters out variants not flagged as "PASSED", variants that aren't SNPs, or variants with more than 2 alleles.
	 * The intervalList generated uses the sequence dictionary from the VCF file.
	 * This is useful as it enforces how the BAM chromosomes are later sorted when the SampleGenotypeProbabilitiesIterator is created.
	 * @param vcfPath The VCF Path to parse
	 * @param samples A list of samples that will subset the VCF.  If empty use all samples in the VCF.
	 * @param retainMonomorphicSNPs If true, retain sites that do not vary in the population (as defined by samples).
	 * @param preserveIntervalNames Set to true to use the genotype site ID (via site.getID) as the interval name
	 * @param vcfWriter (Optional) write the VCF records from the iterator to this file.  Set to null to ignore.
	 * @return An intervalList of variant locations to examine in the BAM file.
	 */
	public static SNPInfoCollection getSNPInfoCollection(
			final Path vcfPath, final List<String> samples, final boolean retainMonomorphicSNPs,
			final int genotypeGCThreshold, final double fractionPassing, final List<String> ignoredChromosomes,
			final VariantContextWriter vcfWriter, final boolean preserveIntervalNames, final Log log) {
		return getSNPInfoCollection(vcfPath, samples, retainMonomorphicSNPs, genotypeGCThreshold, fractionPassing,
				ignoredChromosomes, vcfWriter, preserveIntervalNames, 1, log);
	}

	/**
	 * As {@link #getSNPInfoCollection(Path, List, boolean, int, double, List, VariantContextWriter, boolean, Log)},
	 * decoding the VCF records on {@code numThreads} threads (see {@link ParallelVCFReader}).
	 */
	public static SNPInfoCollection getSNPInfoCollection(
			final Path vcfPath, final List<String> samples, final boolean retainMonomorphicSNPs,
			final int genotypeGCThreshold, final double fractionPassing, final List<String> ignoredChromosomes,
			final VariantContextWriter vcfWriter, final boolean preserveIntervalNames, final int numThreads, final Log log) {

		try (
				final ParallelVCFReader recordReader =
						new ParallelVCFReader(vcfPath, false, numThreads)) {
			final VCFHeader vcfHeader = recordReader.getFileHeader();
			PeekableIterator<VariantContext> vcfIterator = getVCFIterator(vcfHeader, recordReader.iterator(), samples, retainMonomorphicSNPs, genotypeGCThreshold, fractionPassing, ignoredChromosomes, log);
			return new SNPInfoCollection(vcfIterator, vcfHeader.getSequenceDictionary(), preserveIntervalNames, vcfWriter, log);
		}
	}

	/**
	 * As {@link #getVCFIterator(VCFHeader, Iterator, List, boolean, int, double, List, Log)}, but returns one record per
	 * position: the one {@link SNPInfoCollection} selects (see {@link BestVariantPerPositionIterator}).  Use this for a
	 * pass that must see the same record per position as the SNP intervals built by
	 * {@link #getSNPInfoCollection}, given the same filter arguments.
	 */
	public static PeekableIterator<VariantContext> getBestVariantPerPositionIterator (final VCFHeader vcfHeader, final Iterator<VariantContext> records, final List<String> samples, final boolean retainMonomorphicSNPs, final int genotypeGCThreshold, final double fractionPassing,  final List<String> ignoredChromosomes, final Log log) {
		final PeekableIterator<VariantContext> filtered = getVCFIterator(vcfHeader, records, samples, retainMonomorphicSNPs, genotypeGCThreshold, fractionPassing, ignoredChromosomes, log);
		return new PeekableIterator<>(new BestVariantPerPositionIterator(filtered, vcfHeader.getSequenceDictionary()));
	}

	/**
	 * As {@link #getBestVariantPerPositionIterator(VCFHeader, Iterator, List, boolean, int, double, List, Log)}, reading the whole
	 * VCF with a {@link ParallelVCFReader}.  With more than one thread, the VCF is decoded on that many threads and the filters run
	 * on one more thread, ahead of the consumer.  With one thread, everything runs on the calling thread.
	 * Close the result to stop the threads and the reader; the consumer may stop before the end of the VCF.
	 * @param vcf the VCF or BCF to read, which must be indexed
	 */
	public static PeekableIterator<VariantContext> getBestVariantPerPositionIterator (final Path vcf, final List<String> samples, final boolean retainMonomorphicSNPs, final int genotypeGCThreshold, final double fractionPassing, final List<String> ignoredChromosomes, final int numThreads, final Log log) {
		final ParallelVCFReader reader = new ParallelVCFReader(vcf, true, numThreads);
		final PeekableIterator<VariantContext> filtered = getBestVariantPerPositionIterator(reader.getFileHeader(), reader.iterator(), samples, retainMonomorphicSNPs, genotypeGCThreshold, fractionPassing, ignoredChromosomes, log);
		if (numThreads == 1)
			return filtered;
		// Closing this stops the filter thread, then closes the filtered iterators and so the reader.
		return new PeekableIterator<>(new AsyncBufferedIterator<>(filtered, 100, 4, "BestVariantPerPositionIterator-filters"));
	}

	/**
	 * For an iterator of VCF Records, scan the records and build a set of SNP intervals to look at in the BAM.
	 * The intervalList generated uses the sequence dictionary passed in.
	 * @param vcfIterator The iterator of VCF records
	 * @param sd The sequence dictionary
	 * @param log An optional log file to log to.  Can be null.
	 * @return An intervalList of variant locations from the vcfIterator
	 */
	/*
	public static IntervalList getSNPIntervals  (final Iterator<VariantContext> vcfIterator, final SAMSequenceDictionary sd, final Log log) {
		SAMFileHeader h = new SAMFileHeader();
		h.setSequenceDictionary(sd);
		IntervalList result = new IntervalList(h);
		if (log!=null) log.info("Scanning VCF to find potential SNP sites");
		while (vcfIterator.hasNext()) {
			VariantContext site = vcfIterator.next();
			Interval variant = new Interval(site.getContig(), site.getStart(),site.getEnd(), true, site.getID());
			result.add(variant);
		}
		if (log!=null) log.info("Found [" + result.getIntervals().size() +"] potential SNP sites to query.");
		return (result);
	}
	*/
	/**
	 * Also writes the sites that pass variouts filters in the vcfIterator to be written to a VCF Writer.
	 * @param vcfIterator
	 * @param sd
	 * @param log
	 * @param vcfWriter
	 * @return
	 */
	/*
	public static IntervalList getSNPIntervals  (final Iterator<VariantContext> vcfIterator, final SAMSequenceDictionary sd, final Log log, 
												 final VariantContextWriter vcfWriter, final boolean preserveIntervalNames) {
		SAMFileHeader h = new SAMFileHeader();
		h.setSequenceDictionary(sd);
		IntervalList result = new IntervalList(h);
		if (log!=null) log.info("Scanning VCF to find potential SNP sites");
		while (vcfIterator.hasNext()) {
			VariantContext site = vcfIterator.next();

			Interval variant;
			if (preserveIntervalNames)
				variant = new Interval(site.getContig(), site.getStart(),site.getEnd(), true, site.getID());
			else
				variant = new Interval(site.getContig(), site.getStart(),site.getEnd());
			result.add(variant);
			vcfWriter.add(site);
		}
		if (log!=null) log.info("Found [" + result.getIntervals().size() +"] potential SNP sites to query.");
		return (result);
	}
	*/
	
	/*
	public static IntervalAndFrequencyResult getIntervalAndFrequency (final Iterator<VariantContext> vcfIterator, final SAMSequenceDictionary sd, final Log log, final VariantContextWriter vcfWriter, final boolean preserveIntervalNames) {
		IntervalAndFrequencyResult fullResult = new IntervalAndFrequencyResult();

		SAMFileHeader h = new SAMFileHeader();
		h.setSequenceDictionary(sd);
		IntervalList result = new IntervalList(h);
		if (log!=null) log.info("Scanning VCF to find potential SNP sites");
		while (vcfIterator.hasNext()) {
			VariantContext site = vcfIterator.next();
			Interval variant;
			if (preserveIntervalNames)
				variant = new Interval(site.getContig(), site.getStart(),site.getEnd(), true, site.getID());
			else
				variant = new Interval(site.getContig(), site.getStart(),site.getEnd());
			result.add(variant);
			vcfWriter.add(site);
		}
		if (log!=null) log.info("Found [" + result.getIntervals().size() +"] potential SNP sites to query.");
		return (fullResult);

	}
	*/


	/**
	 * If the set of samples is non-empty, validate how many samples overlap in the VCF file and the set of samples.
	 * If the intersect set is of size 0, something is very wrong so throw an error.
	 * If the intersect doesn't find all of the requested samples, something is very wrong so throw an error.
	 * @param vcfReader The VCF reader
	 * @param samples A set of strings of sample names expected to be in the VCF.  If this is empty, this operation is a no-op.
	 * @deprecated use {@link #validateSampleNamesInVCF(VCFHeader, List, Log)}.  Only the header is needed.
	 */
	@Deprecated
	public static List<String> validateSampleNamesInVCF (final VCFFileReader vcfReader, final List<String> samples, final Log log) {
		return validateSampleNamesInVCF(vcfReader.getFileHeader(), samples, log);
	}

	/**
	 * As {@link #validateSampleNamesInVCF(VCFFileReader, List, Log)}, using the sample names from the VCF header.
	 * @param vcfHeader The VCF header
	 */
	public static List<String> validateSampleNamesInVCF (final VCFHeader vcfHeader, final List<String> samples, final Log log) {
		// short circuit for no-op.
		if (samples.isEmpty()) return samples;
		Set<String> samplesInVCF = new HashSet<>(vcfHeader.getSampleNameToOffset().keySet());
		samplesInVCF.retainAll(samples);
		if (samplesInVCF.size()==0) {
			samplesInVCF = vcfHeader.getSampleNameToOffset().keySet();
			throw new IllegalArgumentException("Didn't find any of these samples from the VCF:"+samplesInVCF +" in the submitted a list of samples " + samples.toString());
		}
		
		if (log!=null) {
			String msg = "Found " + Integer.toString(samplesInVCF.size()) + " samples in VCF and requested sample list out of " + Integer.toString(samples.size()) + " requested";
			log.info(msg);
		}
				
		if (samplesInVCF.size()<samples.size()) {
			//TODO log the donors that were not found
			Set<String> missingSamplesInVCF=Sets.difference(new HashSet<String>(samples),samplesInVCF);
			String msg = String.format("Did not find all of the requested samples.  Missing samples %s. Can not continue.", missingSamplesInVCF.toString());
			log.error(msg);			                			
			throw new IllegalArgumentException(msg);
		}

		List<String> finalSamples = new ArrayList<>();
		for (String s: samples)
			if (samplesInVCF.contains(s)) finalSamples.add(s);
		return (finalSamples);
	}

	/**
	 * Validate that all samples in the sampleFile appear in the vcf
	 * @see #validateSampleNamesInVCF(VCFHeader, List, Log)
	 * @param vcf
	 * @param sampleFile
	 */
	public static void validateSampleNamesInVCF (final File vcf, final File sampleFile) {
		try (
				final VCFFileReader vcfReader =
						new VCFFileReader(vcf, false)) {
			validateSampleNamesInVCF(vcfReader.getFileHeader(), ParseBarcodeFile.readCellBarcodeFile(sampleFile), null);
		}
	}

	/**
	 * Runs subContextFromSamples on each VariantContext record to filter a VariantContext record
	 * to only contain data for the samples supplied to this iterator.
	 * @author nemesh
	 *
	 */
	public static class VariantContextSampleTransformer extends TransformingIterator<VariantContext, VariantContext> {
		private final Set<String> sampleNames;
		public VariantContextSampleTransformer(final Iterator<VariantContext> underlyingIterator, final Set<String> sampleNames) {
			super(underlyingIterator);
			this.sampleNames=sampleNames;
		}

		@Override
		public VariantContext next() {
			VariantContext vc = this.underlyingIterator.next();
			return vc.subContextFromSamples(sampleNames, false);
		}
	}

	/**
	 * If there's a file with a list of samples to use, parse that and use that subset of samples
	 * Otherwise, get the list of samples in the VCF header.
	 * @param vcfReader
	 * @return
	 */
	public static List <String> getVCFSamples (final VCFFileReader vcfReader, final File vcfSampleFile) {
		return getVCFSamples(vcfReader.getFileHeader(), vcfSampleFile);
	}

	/**
	 * As {@link #getVCFSamples(VCFFileReader, File)}, using the VCF header.  Only the header is needed.
	 * @param vcfHeader
	 * @return
	 */
	public static List <String> getVCFSamples (final VCFHeader vcfHeader, final File vcfSampleFile) {
		List<String> samples;
		if (vcfSampleFile!=null) {
			IOUtil.assertFileIsReadable(vcfSampleFile);
			samples=ParseBarcodeFile.readCellBarcodeFile(vcfSampleFile);
		} else
			samples=vcfHeader.getSampleNamesInOrder();
		
		// test for duplicate sample IDs.
		ObjectCounter<String> o = new ObjectCounter<>();		
		samples.stream().forEach(x-> o.increment(x));
		o.filterByMinCount(2);
		Set<String> duplicateDonors= new HashSet<String> (o.getKeys());
		if (duplicateDonors.size()>0) {
			String msg=String.format("Duplicate Samples in Sample List %s.  Can not continue.", duplicateDonors.toString());
			log.error(msg);
			throw new IllegalArgumentException(msg);
		}
				
		return samples;
	}

	/**
	 * Returns a writer, or null if the out file is null.
	 * @param vcfReader
	 * @param out
	 * @return
	 */
	public static VariantContextWriter getVCFWriter(final VCFFileReader vcfReader, final File out) {
		return getVCFWriter(vcfReader, out, false);
	}

	/**
	 * As {@link #getVCFWriter(VCFFileReader, File)}, optionally encoding and writing records on a background thread.
	 * With asyncIO, records passed to the writer must not be modified afterwards, and their genotypes should already
	 * be decoded (as {@link ParallelVCFReader} does with more than one thread), so the writer thread never decodes them.
	 * @param asyncIO true to write on a background thread
	 */
	public static VariantContextWriter getVCFWriter(final VCFFileReader vcfReader, final File out, final boolean asyncIO) {
		if (out == null)
			return null;
		return ParallelVariantContextWriter.htsjdkWriter(out, vcfReader.getFileHeader().getSequenceDictionary(), asyncIO);
	}

	/**
	 * Returns a writer, or null if the out file is null.  With several threads a {@code .vcf.gz} output is written by several
	 * threads; every other case uses htsjdk's writer.  See {@link ParallelVariantContextWriter#create}.
	 * @param numThreads the threads the writer may use
	 */
	public static VariantContextWriter getVCFWriter(final SAMSequenceDictionary dictionary, final File out, final int numThreads) {
		return ParallelVariantContextWriter.create(out, dictionary, numThreads);
	}



}
