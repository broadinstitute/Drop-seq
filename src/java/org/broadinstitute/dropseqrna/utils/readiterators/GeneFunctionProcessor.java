package org.broadinstitute.dropseqrna.utils.readiterators;

import htsjdk.samtools.SAMRecord;
import org.broadinstitute.dropseqrna.annotation.functionaldata.*;
import org.broadinstitute.dropseqrna.barnyard.Utils;
import org.broadinstitute.dropseqrna.utils.readiterators.umisort.UMIRead;
import picard.annotation.LocusFunction;

import java.util.*;
import java.util.stream.Collectors;

/**
 * This class abstracts out the logic needed by GeneFunctionIteratorWrapper, but removes the iterator
 * so that the logic can be reused on reads that are generated in different access patterns
 * @author nemesh
 *
 */
public class GeneFunctionProcessor {

	// the delimiter for BAM TAGs
	public static final String DELIMITER = ",";

	private final String geneTag;
	private final String strandTag;
	private final String functionTag;
	private final boolean assignReadsToAllGenes;


	private final FunctionalDataProcessorI fdp;
	
	public GeneFunctionProcessor(final String geneTag, final String strandTag, final String functionTag,
			final boolean assignReadsToAllGenes, final StrandStrategy strandFilterStrategy,
			final Collection<LocusFunction> acceptedLociFunctions, FunctionalDataProcessorStrategy functionStrategy) {
		

		this.geneTag = geneTag;
		this.strandTag = strandTag;
		this.functionTag = functionTag;
		this.assignReadsToAllGenes = assignReadsToAllGenes;
		this.fdp = FunctionalDataProcessorFactory.getFunctionalDataProcessor(strandFilterStrategy,
				acceptedLociFunctions, functionStrategy);
	}
	
	/**
	 * Process the read to test that it passes filters, then the functional annotations are limited to a single tuple
	 * of gene/strand/function for downstream interpretation.
	 * 
	 * @param r The read to process
	 * @return The output read(s).  
	 */
	public List<SAMRecord> processRead (final SAMRecord r) {
		List<SAMRecord> result = new ArrayList<>();

		List<FunctionalData> fdList = getPreferredFunctions(r);

		// If there's no functional data that passes the filters, return.
		if (fdList.isEmpty()) return result;

		// If there's only one functional data result, re-tag the read, and
		// queue it, then short circuit out.
		if (fdList.size() == 1) {
			FunctionalData fd = fdList.getFirst();
			SAMRecord rr = assignTagsToRead(r, fd);
			result.add(rr);
			return result;
		}
		// more than 1 read.
		if (this.assignReadsToAllGenes)
			// if fdList is empty, no records are added
			for (FunctionalData fd : fdList) {
				SAMRecord rr = assignTagsToRead(Utils.getClone(r), fd);
				result.add(rr);
			}
		return result;
	}

	/**
	 * Does the same interpretation as {@link #processRead(SAMRecord)}, but does not modify or copy the read.
	 * Use this when only the resolved gene/strand/function is needed and not a re-tagged read.
	 * 
	 * @param r The read to interpret.  It is not modified.
	 * @return The functional data when the read resolves to exactly one gene/strand/function, which is the case where
	 * {@link #processRead(SAMRecord)} returns a single read.  Null if the read has no functional data that passes the filters,
	 * or if it resolves to more than one.
	 */
	public FunctionalData getSingleFunction (final SAMRecord r) {
		final List<FunctionalData> fdList = getPreferredFunctions(r);
		return fdList.size() == 1 ? fdList.getFirst() : null;
	}

	/**
	 * The functional data of the read that passes the filters, limited to the preferred class to resolve reads that
	 * overlap a coding region on one gene and an intronic region on a different gene.
	 * This filters the data to just the coding gene.
	 * Shared by {@link #processRead(SAMRecord)} and {@link #getSingleFunction(SAMRecord)}.
	 */
	private List<FunctionalData> getPreferredFunctions (final SAMRecord r) {
		final List<FunctionalData> fdList = getReadFunctions(r, true);
		if (fdList.isEmpty()) return fdList;
		return fdp.filterToPreferredAnnotations(fdList);
	}

	/**
	 * For a list of reads that should be interpreted as a single "unit" (such as multiple reads that share the same query name).
	 * This is useful to interpret primary/secondary alignments of the same read.
	 * Filters reads to a preferred functional annotation (coding>intronic>intergenic), or none if ambiguous
	 * @param recs A list of SAMRecords that come from the same observation
	 * @return A read with tags that best represents this group.  This can also return null if read group is ambiguous.
	 */
	public SAMRecord processReads (final List<SAMRecord> recs) {
		final FunctionalData fd = resolveToSingleFunction(recs.stream()
				.flatMap(r -> getReadFunctions(r, true).stream())
				.collect(Collectors.toList()));
		if (fd == null) return null;
		return (assignTagsToRead(recs.getFirst(), fd));
	}

	/**
	 * For a SAMRecord, generate the list of functional data captured by this read.
	 * This extracts the functional data tags from the read and converts it into the new domain.
	 * If filter is true, defer to the functional data processor strategy for how to further process the functional data.
	 * If filter is false, construct all functional data and pass it on.
	 * @param r The read to process
	 * @param filter Set to true to filter the output using the given FunctionalDataProcessorStrategy.
	 * @return A list of 0 or more FunctionalData objects.
	 */
	public List<FunctionalData> getReadFunctions(final SAMRecord r, boolean filter) {
		return getReadFunctions(r.getStringAttribute(this.geneTag), r.getStringAttribute(this.strandTag),
				r.getStringAttribute(this.functionTag), r.getReadNegativeStrandFlag(), filter);
	}





	private SAMRecord assignTagsToRead(final SAMRecord r,
			final FunctionalData fd) {
		r.setAttribute(geneTag, fd.getGene());
		r.setAttribute(strandTag, fd.getGeneStrand());
		if (fd.getLocusFunction() != null) {
			r.setAttribute(functionTag, fd.getLocusFunction().name());
		}
		return (r);
	}

	public static LocusFunction[] getLocusFunctionFromRead(final String functionList) {
		String[] fl = functionList.split(DELIMITER);
		LocusFunction[] result = new LocusFunction[fl.length];
		for (int i = 0; i < fl.length; i++) {
			LocusFunction lf = LocusFunction.valueOf(fl[i]);
			result[i] = lf;
		}
		return result;
	}

	/**
	 * Overload of {@link #getReadFunctions(SAMRecord, boolean)} for the compact {@link UMIRead}, which carries the
	 * gene, strand and function tag values and the read strand but is not a SAMRecord.
	 */
	public List<FunctionalData> getReadFunctions(final UMIRead r, boolean filter) {
		return getReadFunctions(r.gene, r.geneStrand, r.geneFunction, r.negativeStrand, filter);
	}

	/**
	 * Overload of {@link #processReads(List)} for {@link UMIRead}s, with the same semantics: the reads are one
	 * "unit" (such as primary/secondary alignments of the same read), and the result is the primary read (the first
	 * read if none is primary, so the result does not depend on the order of the reads) re-assigned to the single preferred gene/strand/function, or null if the reads are ambiguous or none pass the filters.
	 * <p>
	 * This takes a Collection rather than a List only because List&lt;SAMRecord&gt; and List&lt;UMIRead&gt; have the same erasure.
	 */
	public UMIRead processReads(final Collection<UMIRead> recs) {
		final FunctionalData fd = resolveToSingleFunction(recs.stream()
				.flatMap(r -> getReadFunctions(r, true).stream())
				.collect(Collectors.toList()));
		if (fd == null) return null;
		final String function = fd.getLocusFunction() == null ? null : fd.getLocusFunction().name();
		UMIRead representative = null;
		for (final UMIRead r : recs) {
			if (r.primary) {
				representative = r;
				break;
			}
			if (representative == null) representative = r;
		}
		return representative.withGeneAssignment(fd.getGene(), fd.getGeneStrand(), function);
	}

	/**
	 * The single implementation of {@link #getReadFunctions(SAMRecord, boolean)} and {@link #getReadFunctions(UMIRead, boolean)}.
	 * @param geneList the gene tag value, or null if the read has none
	 * @param strandList the gene strand tag value, or null
	 * @param functionList the gene function tag value, or null
	 * @param negativeStrand true if the read maps to the negative strand
	 */
	private List<FunctionalData> getReadFunctions(final String geneList, final String strandList,
			final String functionList, final boolean negativeStrand, boolean filter) {

		// If you're missing the gene, you can't use this read.
		// If care about strand, and you're missing the strand, you can't use this read.
		// If care about function, and you're missing the  function, you can't use this read.
		if ((geneList == null) ||
				(fdp.getStrandStrategy() != null && strandList == null) ||
				(!fdp.getAcceptedFunctions().isEmpty() && functionList == null)){
			return Collections.emptyList();
		}

		// there's at least one good copy of the read. Does the read match on
		// strand/gene, or is it assigned to multiple genes?
		final String[] genes = geneList.split(DELIMITER);
		final String[] strands = (strandList == null? null: strandList.split(DELIMITER));
		final LocusFunction[] locusFunctions = (functionList == null? null: getLocusFunctionFromRead(functionList));
		// if filtering is required, then apply filtering here.
		// otherwise build all functional data.
		List<FunctionalData> fdList;
		if (filter)
			fdList = fdp.getFilteredFunctionalData(genes, strands, locusFunctions, negativeStrand);
		else
			fdList = FunctionalData.buildFD(genes, strands, locusFunctions, fdp.getStrandStrategy(), fdp.getAcceptedFunctions(), negativeStrand);
		return (fdList);
	}

	/**
	 * The single implementation of the logic shared by {@link #processReads(List)} and {@link #processReads(Collection)}.
	 * @param fdList the functional data of all reads of one "unit"
	 * @return the one functional data that represents the unit, or null if none pass the filters or they are ambiguous.
	 */
	private FunctionalData resolveToSingleFunction(List<FunctionalData> fdList) {
		// If there's no functional data that passes the filters, return.
		if (fdList.isEmpty()) return null;

		// filter to only the preferred class to resolve reads that overlap a coding region on one gene
		// and an intronic region on a different gene.
		// this filters the data to just the coding gene.
		fdList = fdp.filterToPreferredAnnotations(fdList);

		// Why a set?  If there are multiple reads that have a single consistent result, we can use that.
		// This deals with multiple reads that map to the same gene, especially useful for MetaGene discovery where
		// the newly applied tag can be identical.
		// Some metagenes are on opposite strands, which makes this more complex.
		// equals might be better implemented as the interpreted functional annotation + gene name
		// instead of testing for the number of unique FunctionalData objects by equals, test the how
		// many have the same gene and type.

//		Set<FunctionalData> fdSet = new HashSet<>(fdList);
//
//		if (fdSet.size() == 1) {
//			FunctionalData fd = fdList.getFirst();
//            return (assignTagsToRead(recs.getFirst(), fd));
//		}

		// test if all functional annotations are the same as the first entry.
		FunctionalData first = fdList.getFirst();
		boolean allSame = fdList.stream().allMatch(first::sameGeneAndType);
		// if so, that is the answer.
		if (allSame)
			return first;

		return null;
	}

	public FunctionalDataProcessorI getFdp() {
		return fdp;
	}

}
