package org.broadinstitute.dropseqrna.barnyard.digitalallelecounts;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.variant.variantcontext.*;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.*;

public class BestVariantPerPositionIteratorTest {

	private static final SAMSequenceDictionary DICT = new SAMSequenceDictionary(Arrays.asList(
			new SAMSequenceRecord("chr1", 1000), new SAMSequenceRecord("chr2", 1000)));
	private static final Allele REF = Allele.create("A", true);

	private static VariantContext vc(final String contig, final int pos, final String alt, final String id, final int refHomCount, final int hetCount) {
		final Allele altAllele = Allele.create(alt);
		final List<Genotype> genotypes = new ArrayList<>();
		for (int i = 0; i < refHomCount; i++)
			genotypes.add(new GenotypeBuilder("r" + i, Arrays.asList(REF, REF)).make());
		for (int i = 0; i < hetCount; i++)
			genotypes.add(new GenotypeBuilder("h" + i, Arrays.asList(REF, altAllele)).make());
		return new VariantContextBuilder("test", contig, pos, pos, Arrays.asList(REF, altAllele))
				.id(id).genotypes(genotypes).make();
	}

	private static List<String> ids(final List<VariantContext> input) {
		final List<String> result = new ArrayList<>();
		new BestVariantPerPositionIterator(input.iterator(), DICT).forEachRemaining(v -> result.add(v.getID()));
		return result;
	}

	@Test
	public void testSingleRecordsPassThrough() {
		Assert.assertEquals(ids(Arrays.asList(vc("chr1", 10, "G", "a", 5, 1), vc("chr1", 20, "G", "b", 5, 1), vc("chr2", 5, "G", "c", 5, 1))),
				Arrays.asList("a", "b", "c"));
	}

	@Test
	public void testHighestMinorAlleleFrequencyWins() {
		// the second record at chr1:10 has the higher MAF, so it is chosen even though it is not first.
		Assert.assertEquals(ids(Arrays.asList(
				vc("chr1", 10, "G", "low", 9, 1), vc("chr1", 10, "C", "high", 5, 5), vc("chr1", 10, "T", "mid", 7, 3),
				vc("chr1", 20, "G", "other", 5, 1))),
				Arrays.asList("high", "other"));
	}

	@Test
	public void testTieGoesToFirst() {
		Assert.assertEquals(ids(Arrays.asList(vc("chr1", 10, "G", "first", 5, 5), vc("chr1", 10, "C", "second", 5, 5))),
				Collections.singletonList("first"));
	}

	@Test
	public void testEmpty() {
		Assert.assertEquals(ids(Collections.emptyList()), Collections.emptyList());
	}
}
