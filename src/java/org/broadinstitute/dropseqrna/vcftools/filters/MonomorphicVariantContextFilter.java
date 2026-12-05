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
package org.broadinstitute.dropseqrna.vcftools.filters;

import htsjdk.samtools.util.Log;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.VariantContext;
import org.broadinstitute.dropseqrna.utils.FilteredIterator;

import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Set;

/**
 * Filters VariantContext that are monomorphic. If all samples for the given
 * set/data are invariant, reject this data. IE: if all 5 samples were ref,
 * there's no information here.
 *
 * @author nemesh
 *
 */
public class MonomorphicVariantContextFilter extends FilteredIterator <VariantContext> {

	private static final Log log = Log.getInstance(MonomorphicVariantContextFilter.class);
	
	final List<String> vcfSamples;
	private final Set<String> vcfSampleSet;
	// Do the records hold exactly vcfSamples?  Decided from the first record; if so the genotypes are scanned directly, without a lookup by sample name.
	private Boolean recordsHoldExactlyVcfSamples = null;

	public MonomorphicVariantContextFilter(final Iterator<VariantContext> underlyingIterator, final List<String> vcfSamples) {
		super(underlyingIterator);
		this.vcfSamples=vcfSamples;
		this.vcfSampleSet=new HashSet<>(vcfSamples);
	}

	/**
	 * Reject the record if every called genotype of the samples is hom-ref, or every one is hom-var.  A record with no
	 * hom-ref, hom-var or het genotype is also rejected.  Stops at the first het genotype, or once both a hom-ref and a
	 * hom-var genotype have been seen, since the record then can not be rejected.
	 */
	@Override
	public boolean filterOut(final VariantContext rec) {
		if (recordsHoldExactlyVcfSamples==null)
			recordsHoldExactlyVcfSamples = rec.getSampleNames().equals(vcfSampleSet);

		boolean sawHomRef=false;
		boolean sawHomVar=false;
		if (recordsHoldExactlyVcfSamples && rec.getNSamples()==vcfSampleSet.size()) {
			for (final Genotype g: rec.getGenotypes()) {
				if (g.isHet()) return false;
				if (g.isHomRef()) sawHomRef=true;
				else if (g.isHomVar()) sawHomVar=true;
				if (sawHomRef && sawHomVar) return false;
			}
		} else {
			for (final String s: vcfSamples) {
				final Genotype g = rec.getGenotype(s);
				if (g==null) continue;
				if (g.isHet()) return false;
				if (g.isHomRef()) sawHomRef=true;
				else if (g.isHomVar()) sawHomVar=true;
				if (sawHomRef && sawHomVar) return false;
			}
		}
		return true;
	}

	@Override
	public void logFilterResults() {
		String msg = String.format("Records pass [%d] records fail [%d] ",this.getRecordsPassed(), this.getRecordsFailed());  
		log.info(msg);				
	}

}
