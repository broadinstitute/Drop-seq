package org.broadinstitute.dropseqrna.barnyard.digitalallelecounts;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.util.IterableOnceIterator;
import htsjdk.variant.variantcontext.VariantContext;
import org.broadinstitute.dropseqrna.utils.GroupingIterator;

import java.io.IOException;
import java.util.Collections;
import java.util.Comparator;
import java.util.Iterator;
import java.util.ArrayList;
import java.util.List;

import static org.broadinstitute.dropseqrna.vcftools.filters.MinorAlleleFreqVariantContextFilter.calculateMinorAlleleFrequency;

/**
 * Collapses a coordinate-sorted stream of VariantContexts to one record per position.  Records at the same
 * position (same contig, start and end) are grouped, and the one with the highest minor allele frequency is
 * returned; ties go to the first in file order.  Used so that every pass over a VCF picks the same record.
 */
public class BestVariantPerPositionIterator extends IterableOnceIterator<VariantContext> {

	private final GroupingIterator<VariantContext> groupingIterator;

	public BestVariantPerPositionIterator(final Iterator<VariantContext> underlyingIterator, final SAMSequenceDictionary sd) {
		this.groupingIterator = new GroupingIterator<>(underlyingIterator, new VariantContextPositionComparator(sd));
	}

	@Override
	public boolean hasNext() {
		return groupingIterator.hasNext();
	}

	@Override
	public VariantContext next() {
		return getBestVC(groupingIterator.next());
	}

	/** Closes the underlying iterator. */
	@Override
	public void close() throws IOException {
		groupingIterator.close();
	}

	/**
	 * Given a list of VariantContext objects that are all at the same genomic position,
	 * pick a representative one: the one with the highest minor allele frequency in the population.
	 */
	static VariantContext getBestVC(final List<VariantContext> list) {
		if (list.size() == 1)
			return list.get(0);

		final List<Double> freqList = new ArrayList<>();
		for (final VariantContext vc : list) {
			double maf = calculateMinorAlleleFrequency(vc, -1);
			maf = Math.min(maf, 1 - maf);
			freqList.add(maf);
		}
		return list.get(freqList.indexOf(Collections.max(freqList)));
	}
}

class VariantContextPositionComparator implements Comparator<VariantContext> {
	private final SAMSequenceDictionary dict;

	VariantContextPositionComparator(final SAMSequenceDictionary dict) {
		this.dict = dict;
	}

	@Override
	public int compare(final VariantContext o1, final VariantContext o2) {
		int cmp = dict.getSequenceIndex(o1.getContig()) - dict.getSequenceIndex(o2.getContig());
		if (cmp == 0)
			cmp = o1.getStart() - o2.getStart();
		if (cmp == 0)
			cmp = o1.getEnd() - o2.getEnd();
		return cmp;
	}
}
