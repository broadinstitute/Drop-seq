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
package org.broadinstitute.dropseqrna.annotation;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.apache.commons.collections4.map.HashedMap;

import htsjdk.samtools.AlignmentBlock;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.Log;
import htsjdk.samtools.util.OverlapDetector;
import picard.annotation.Gene;
import picard.annotation.Gene.Transcript;
import picard.annotation.Gene.Transcript.Exon;
import picard.annotation.LocusFunction;

public class AnnotationUtils {

	@SuppressWarnings("unused")
	private final Log log = Log.getInstance(AnnotationUtils.class);

	// Initialization-on-demand holder: the instance is created once, safely, even if the first calls to getInstance()
	// come from several threads at the same time.
	private static class SingletonHolder {
		private static final AnnotationUtils INSTANCE = new AnnotationUtils();
	}

	private static Map<LocusFunction, Integer> functionScores;

	private AnnotationUtils() {
		functionScores = new HashMap<>();
		functionScores.put(LocusFunction.CODING, 5);
		functionScores.put(LocusFunction.UTR, 4);
		functionScores.put(LocusFunction.INTRONIC, 3);
		functionScores.put(LocusFunction.RIBOSOMAL, 2);
		functionScores.put(LocusFunction.INTERGENIC, 1);
	}

	public static AnnotationUtils getInstance() {
		return SingletonHolder.INSTANCE;
	}


	/**
	 * For a read, split into the alignment blocks.
	 * For each alignment block, determine the genes the block overlaps, and the locus function of those genes.
	 *
	 * Each alignment block can generate a different functional annotation on the same gene.  These should be retained.
	 * For example, block one can align to an exon, and block two to an intron, and both those annotations are retained.
	 *
	 * Only retain genes where alignment blocks all reference that gene.  If block one refers to genes A,B and block two to gene A only, then only retain gene A.
	 *
	 * @param rec The record to generate a list of locus function data for
	 * @param geneOverlapDetector The gene models to test
	 * @param pcrRequiredOverlap What fraction of the read must overlap a locus function to be included in the annotation.  If this parameter is set to 0, then if any
	 *                           bases are overlap an annotation it is included in the output.  StarSolo / CellRanger would set this to 50.0, then only
	 *                           functional annotations with > 50% overlap would be included.  This forces a gene to have at most one annotation (coding, intronic, etc) instead
	 *                           of multiple annotations (coding + intronic).
	 */
	public Map<Gene, List<LocusFunction>> getFunctionalDataForRead (final SAMRecord rec, final OverlapDetector<Gene> geneOverlapDetector, double pcrRequiredOverlap) {
		List<AlignmentBlock> alignmentBlocks = rec.getAlignmentBlocks();
		List<Interval> intervals = new ArrayList<>(alignmentBlocks.size());
		for (AlignmentBlock block: alignmentBlocks)
			intervals.add(getInterval(rec.getReferenceName(), block));
		return getFunctionalDataForIntervals(intervals, geneOverlapDetector, pcrRequiredOverlap);
	}

	/**
	 * Get the genes and locus functions for a set of intervals (for a read, its alignment blocks), applying the same
	 * rules as {@link #getFunctionalDataForRead}: only genes common to all intervals are retained, and the
	 * pctRequiredOverlap threshold is applied against the total length of the intervals.
	 *
	 * @param intervals The intervals to interrogate.
	 * @param geneOverlapDetector The gene models to test
	 * @param pcrRequiredOverlap See {@link #getFunctionalDataForRead}.
	 */
	public Map<Gene, List<LocusFunction>> getFunctionalDataForIntervals (final List<Interval> intervals, final OverlapDetector<Gene> geneOverlapDetector, double pcrRequiredOverlap) {
		List<Map<Gene, int[]>> map = new ArrayList<>(intervals.size());
		// the effective length is the sum of the interval lengths.
		int readLength=0;
		for (Interval interval: intervals) {
			readLength+=interval.length();
			map.add(getFunctionalDataForInterval(interval, geneOverlapDetector));
		}
		// simplify genes by only using genes that are common to all intervals that pass the required number of bases of total overlap
		return simplifyFunctionalDataAcrossAlignmentBlocks(map, readLength, pcrRequiredOverlap);
	}

	private static final LocusFunction[] LOCUS_FUNCTIONS = LocusFunction.values();

	/**
	 * Get a list of functional data - genes and their locus functions for an interval.
	 * A gene can appear multiple times in the output with different locus functions.
	 * @param interval The interval to interrogate
	 * @param geneOverlapDetector The gene model to interrogate.
	 * @return A map from each gene that is overlapped to its functional annotation(s).
	 */
	private Map<Gene, int[]> getFunctionalDataForInterval (final Interval interval, final OverlapDetector<Gene> geneOverlapDetector) {

		Map<Gene, int[]> result = new HashMap<>();

		final Collection<Gene> overlappingGenes = geneOverlapDetector.getOverlaps(interval);
		for (Gene g: overlappingGenes) {
			LocusFunction [] locusFunctionArray = getLocusFunctionsByInterval(interval, g);
			// don't simplify to the unique list of functions.
			// simply return the number of counts of each LocusFunction (indexed by ordinal) for each gene in this interval.
			int[] counts = new int[LOCUS_FUNCTIONS.length];
			for (LocusFunction f: locusFunctionArray)
				counts[f.ordinal()]++;
			result.put(g, counts);
		}
		return (result);
	}

	/**
	 * Given the genes and functional annotations for each alignment block, simplify results to the read.
	 * Only retain genes that are common across alignment blocks.
	 *
	 * Locus function counts are held in int[] arrays indexed by LocusFunction.ordinal() (see LOCUS_FUNCTIONS) rather than
	 * in per-gene maps, which avoids allocating and boxing a HashMap for every gene of every alignment block of every read.
	 * Note that this method modifies its input: the gene maps are pruned to the common genes.
	 *
	 * @param map One entry per alignment block, in read order.  Each maps a gene overlapped by that block to the number of
	 *            bases in the block with each locus function (counts indexed by LocusFunction.ordinal()).
	 * @param readLength the sum of the alignment block lengths.
	 * @param pcrRequiredOverlap see getFunctionalDataForRead.
	 * @return For each gene common to all blocks, the locus functions retained for it, in LocusFunction ordinal order.
	 */
	Map<Gene, List<LocusFunction>> simplifyFunctionalDataAcrossAlignmentBlocks (List<Map<Gene, int[]>> map,
																						int readLength, double pcrRequiredOverlap) {

		// remove Alignment blocks with empty gene maps.
		// this might not be a good move - more consistent to make sure a read consistently touches the same
		// gene across alignment blocks and isn't partially intergenic.
		// map.entrySet().removeIf(entry -> entry.getValue().isEmpty());

		// if map is empty.
		if (map.isEmpty())
			return Collections.emptyMap();

		// Now that you have blocks with genes,
		// initialize with the genes from the first alignment block.
		// find the genes common to all blocks.
		// Note this is a live view of the first block's map, so the first block's map is pruned as a side effect.
		Set<Gene> commonGenes = map.get(0).keySet();
		for (int i=1; i<map.size(); i++)
			commonGenes.retainAll(map.get(i).keySet());

		// no genes in common (including reads that overlap no genes at all.)
		// Return before allocating any of the merge structures below: this is the common case for intergenic reads.
		// The result is read-only to callers, so a shared immutable empty map is fine.
		if (commonGenes.isEmpty())
			return Collections.emptyMap();

		// Prune the alignment blocks to the common gene set.
		for (Map<Gene, int[]> blockMap: map)
			blockMap.keySet().retainAll(commonGenes);

		// merge the locus function counts for each gene across blocks.
		// Each gene gets one int[] (indexed by LocusFunction ordinal) that the block counts are summed into
		// element by element, instead of merging per-gene maps of boxed Integers.
		// This stays a HashMap keyed by Gene (not an array/LinkedHashMap) so that gene iteration order,
		// which decides the order of genes with identical names after sorting downstream, is unchanged.
		Map<Gene, int[]> readMap = new HashMap<>();
		for (Map<Gene, int[]> blockMap: map) {
			for (Map.Entry<Gene, int[]> entry: blockMap.entrySet()) {
				int[] blockCounts = entry.getValue();
				int[] lf = readMap.computeIfAbsent(entry.getKey(), k -> new int[LOCUS_FUNCTIONS.length]);
				for (int i=0; i<lf.length; i++)
					lf[i]+=blockCounts[i];
			}
		}

		// filter by how much the locus functions are used.
		// this may involve the function using more than some fraction of the read length.
		// transforms the base-level counts of the locus function to the unique locus functions.

		// if there are both coding and UTR bases
		// then sum the two annotations to calculate the overlap
		// and emit both annotations.

		Map<Gene, List<LocusFunction>> result = new HashMap<>();

		for (Map.Entry<Gene, int[]> entry: readMap.entrySet()) {
			int[] lf = entry.getValue();
			List<LocusFunction> resultGene = result.computeIfAbsent(entry.getKey(), k-> new ArrayList<>());

			// sum the coding + UTR for those weird edge cases.
			int codingPlusUTR=lf[LocusFunction.CODING.ordinal()]+lf[LocusFunction.UTR.ordinal()];

			// walk the locus functions in ordinal order, so the list for each gene has a deterministic order.
			// Each locus function is visited exactly once, so it can't be added to a gene's list twice.
			for (LocusFunction locusFunction: LOCUS_FUNCTIONS) {
				int size = lf[locusFunction.ordinal()];
				// only locus functions that were seen at least once.  (The old per-gene counters only held keys that
				// had been incremented; a zero in the array means the same thing as a missing key did.)
				if (size==0) continue;
				// if you're in CODING or UTR, use the summed value if it's larger.
				if ((locusFunction==LocusFunction.CODING || locusFunction==LocusFunction.UTR) && codingPlusUTR > size)
					size=codingPlusUTR;
				double pct = ((double) size/ (double) readLength)*100;
				// special case: INTERGENIC annotation of any length is retained.
				// this mimics STARsolo (I hope).
				if (pct > pcrRequiredOverlap || locusFunction==LocusFunction.INTERGENIC) {
					resultGene.add(locusFunction);
				}
			}
		}

		// return of gene to locus function.
		return result;
	}


	/**
	 * Get the LocusFunction on a gene by gene basis for the alignment blocks of this read.
	 * If a read is split into multiple blocks, each block should point to the same gene - if blocks point to
	 * different genes (which can't happen, you can't splice different genes together), then that gene result should not be returned.
	 * Instead, return null in those cases.
	 * @param rec
	 * @param g
	 * @return
	 */
	private LocusFunction getLocusFunctionForRead (final SAMRecord rec, final Gene g, double pcrRequiredOverlap) {

		List<AlignmentBlock> alignmentBlocks = rec.getAlignmentBlocks();

        LocusFunction [] blockSummaryFunction = new LocusFunction[alignmentBlocks.size()];
        Set<Gene> temp = new HashSet<>();
        temp.add(g);
		// instead of summarizing block functions build an array of locus functions per base over
		// all bases of the read, then get the majority locus function.
        for (int i=0; i<alignmentBlocks.size(); i++) {
        	AlignmentBlock alignmentBlock =alignmentBlocks.get(i);

        	LocusFunction [] blockFunctions=getLocusFunctionsByBlock(alignmentBlock, temp);
        	LocusFunction blockFunction = getLocusFunction(blockFunctions, false);
        	blockSummaryFunction[i]=blockFunction;
        }

        LocusFunction readFunction = getLocusFunction(blockSummaryFunction, false);
		return readFunction;
	}



	public Map<Gene, LocusFunction> getLocusFunctionForReadByGene (final SAMRecord rec, final OverlapDetector<Gene> geneOverlapDetector, double pcrRequiredOverlap) {
		Map<Gene, LocusFunction> result = new HashMap<>();
		final Interval readInterval = new Interval(rec.getReferenceName(), rec.getAlignmentStart(), rec.getAlignmentEnd(), rec.getReadNegativeStrandFlag(), rec.getReadName());
		final Collection<Gene> overlappingGenes = geneOverlapDetector.getOverlaps(readInterval);

        for (Gene g: overlappingGenes) {
        	LocusFunction f = getLocusFunctionForRead(rec, g, pcrRequiredOverlap);
            result.put(g, f);
        }
        return result;
	}


	/**
	 * For each alignment block, see which genes have exons that intersect it.
	 * Only count genes where the alignment blocks are consistent - either the alignment blocks point to the same gene, or
	 * an alignment block points to a gene and the other to no genes/exons in the set.
	 * Note that this is not strand specific, which may cause problems if a read overlaps two genes on opposite strands that have overlapping exons.
	 * @param rec
	 * @param genes A set of genes that the read originally overlaps.
	 * @return
	 */
	//TODO: if this is used in the future, make it strand specific.
	public Set<Gene> getConsistentExons (final SAMRecord rec, final Set<Gene> genes, final boolean allowMultiGeneReads) {

		Set<Gene> result = new HashSet<>();
		String refName = rec.getReferenceName();
		List<AlignmentBlock> alignmentBlocks = rec.getAlignmentBlocks();
		for (AlignmentBlock b: alignmentBlocks) {
			Set<Gene> blockGenes = getAlignmentBlockonGeneExon(refName, b, genes);
			result.addAll(blockGenes);
			/*
			// if result is not empty and blockGenes isn't empty, intersect the set and set the result as this new set.
			if (result.size()>0 && blockGenes.size()>0) {
				if (allowMultiGeneReads) result.addAll(blockGenes);
				if (!allowMultiGeneReads)  result.retainAll(blockGenes);
			} else
				// if blockGenes is populated and you're here, then result is empty, so set result to these results
				result=blockGenes;
			*/
		}
		if (!allowMultiGeneReads & result.size()>1) return new HashSet<>();
		return result;
	}



	private Set<Gene> getAlignmentBlockonGeneExon(final String refName, final AlignmentBlock b, final Set<Gene> genes) {
		Set<Gene> result = new HashSet<>();
		for (Gene g: genes)
			if (getAlignmentBlockOverlapsExon(refName, b, g))
				result.add(g);
		return (result);
	}

	private boolean getAlignmentBlockOverlapsExon (final String refName, final AlignmentBlock b, final Gene g) {

		Interval ib = getInterval(refName, b);

		for (Transcript t: g)
			for (Exon e: t.exons) {
				Interval ei = getInterval(refName, e);
				if (ib.intersects(ei))
					return true;
			}
		return false;
	}

	private Interval getInterval (final String refName, final Exon e) {
		Interval i = new Interval(refName, e.start,e.end);
		return (i);
	}

	private Interval getInterval (final String refName, final AlignmentBlock b) {
		int s = b.getReferenceStart();
		int e = s + b.getLength()-1;
		Interval i = new Interval(refName, s,e);
		return (i);
	}



	public LocusFunction getLocusFunction (final Collection<LocusFunction> locusFunctions, final boolean conservative) {
		if (locusFunctions.size()==0) return LocusFunction.INTERGENIC;
		LocusFunction[] array = locusFunctions.toArray(new LocusFunction[locusFunctions.size()]);
		return getLocusFunction(array, conservative);
	}

	/**
	 * Summarize the locus functions that are at base-by-base level to a single annotation.
	 *
	 * @param locusFunctions
	 * @param conservative If true, only return a LocusFunction if all locusFunctions are the same, otherwise return null.  If false, return the "best" annotation, where annotations like coding are preferred over intronic,intergenic.
	 * @return
	 */
	public LocusFunction getLocusFunction (final LocusFunction[] locusFunctions, final boolean conservative) {
		if (locusFunctions==null || locusFunctions.length==0) return (null);
		if (conservative) {
			LocusFunction f = locusFunctions[0];
			for (LocusFunction lf: locusFunctions)
				if (lf!=f) return null;
			return f;
		}

		int bestScore=Integer.MIN_VALUE;
		LocusFunction bestFunction=LocusFunction.INTERGENIC;
		for (LocusFunction f: locusFunctions) {
			int score = functionScores.get(f);
			if (score>bestScore) {
				bestScore=score;
				bestFunction=f;
			}
		}
		return bestFunction;
	}


	public LocusFunction [] getLocusFunctionsByBlock (final AlignmentBlock b, final Collection<Gene> overlappingGenes) {
		// Get functional class for each position in the alignment block.
        final LocusFunction[] locusFunctions = new LocusFunction[b.getLength()];

        // By default, if base does not overlap with rRNA or gene, it is intergenic.
        Arrays.fill(locusFunctions, 0, locusFunctions.length, LocusFunction.INTERGENIC);

        for (final Gene gene : overlappingGenes)
			for (final Gene.Transcript transcript : gene)
				transcript.assignLocusFunctionForRange(b.getReferenceStart(), locusFunctions);
        return locusFunctions;
	}

	public LocusFunction [] getLocusFunctionsByBlock (final Interval interval, final Collection<Gene> overlappingGenes) {
		// Get functional class for each position in the alignment block.
        final LocusFunction[] locusFunctions = new LocusFunction[interval.length()];

        // By default, if base does not overlap with rRNA or gene, it is intergenic.
        Arrays.fill(locusFunctions, 0, locusFunctions.length, LocusFunction.INTERGENIC);

        for (final Gene gene : overlappingGenes)
			for (final Gene.Transcript transcript : gene)
				transcript.assignLocusFunctionForRange(interval.getStart(), locusFunctions);
        return locusFunctions;
	}



	/**
	 * Generates the locus function at each base of the interval.
	 * @param i The interval to query
	 * @param gene the gene to query
	 * @return The functional annotations at each base in the interval
	 */
	public LocusFunction[] getLocusFunctionsByInterval (final Interval i, final Gene gene) {

		// Get functional class for each position in the alignment block.
        final LocusFunction[] locusFunctions = new LocusFunction[i.length()];

        // By default, if base does not overlap with rRNA or gene, it is intergenic.
        Arrays.fill(locusFunctions, 0, locusFunctions.length, LocusFunction.INTERGENIC);

		final int start = i.getStart();
		final int end = start + locusFunctions.length - 1;
		for (final Gene.Transcript transcript : gene)
			assignLocusFunctionForRange(transcript, start, end, locusFunctions);
        return locusFunctions;
	}

	/**
	 * Equivalent to Transcript.assignLocusFunctionForRange(start, locusFunctions), but works on ranges rather than
	 * testing every base against every exon, which is O(bases * exons).
	 * A base inside the transcript is INTRONIC, upgraded to UTR if inside an exon, upgraded to CODING if the
	 * exon base is also inside the coding region.  A base is only ever upgraded, never downgraded.
	 * Does not depend on the exons being sorted.
	 */
	private static void assignLocusFunctionForRange(final Transcript transcript, final int start, final int end,
													final LocusFunction[] locusFunctions) {
		final int lo = Math.max(start, transcript.transcriptionStart);
		final int hi = Math.min(end, transcript.transcriptionEnd);
		if (lo > hi) return;
		raise(locusFunctions, start, lo, hi, LocusFunction.INTRONIC);
		for (final Exon exon : transcript.exons) {
			final int exonLo = Math.max(lo, exon.start);
			final int exonHi = Math.min(hi, exon.end);
			if (exonLo > exonHi) continue;
			final int codingLo = Math.max(exonLo, transcript.codingStart);
			final int codingHi = Math.min(exonHi, transcript.codingEnd);
			if (codingLo > codingHi) {
				raise(locusFunctions, start, exonLo, exonHi, LocusFunction.UTR);
			} else {
				raise(locusFunctions, start, exonLo, codingLo - 1, LocusFunction.UTR);
				raise(locusFunctions, start, codingLo, codingHi, LocusFunction.CODING);
				raise(locusFunctions, start, codingHi + 1, exonHi, LocusFunction.UTR);
			}
		}
	}

	/** Set locusFunctions for reference positions [from, to] to f where f outranks the current value. */
	private static void raise(final LocusFunction[] locusFunctions, final int start, final int from, final int to,
							  final LocusFunction f) {
		final int rank = f.ordinal();
		for (int pos = from; pos <= to; pos++) {
			final int idx = pos - start;
			if (locusFunctions[idx].ordinal() < rank)
				locusFunctions[idx] = f;
		}
	}


	Map<String, String> parseOptionalFields(final String optional) {
		Map<String, String> result = new HashMap<>();
		String [] o = optional.split(";");
		for (String s: o) {
			s=s.replaceAll("\"", "");
			s=s.trim();
			if (s.isEmpty()) {
			    continue;
            }
			String [] z= s.split(" ");
			if (z.length >= 2) {
				// Skip things like: gene_id ""
				String k = z[0];
				String v = z[1];
				result.put(k, v);
			}
		}
		return (result);
	}

	public static String strandToString(final boolean isPositiveStrand) {
		if (isPositiveStrand) return "+";
		return "-";
	}


	/**
	 * Given a BAM record and Gene object, output the functional class of the read.
	 * When a read overlaps multiple locus functions, the top function is selected in the order 1) exon 2) intron 3) UTR 4) intergenic.
	 * This means a read that overlaps both an exon and an intron is annotated as exonic
	 * @param rec The sam Record
	 * @param geneOverlapDetector An overlap detector, such as that produced by GeneAnnotationReader.
	 * @return The function of the read.
	 */
	/*
	public LocusFunction getLocusFunctionForRead (final SAMRecord rec, final OverlapDetector<Gene> geneOverlapDetector) {
		final Interval readInterval = new Interval(rec.getReferenceName(), rec.getAlignmentStart(), rec.getAlignmentEnd());
		final Collection<Gene> overlappingGenes = geneOverlapDetector.getOverlaps(readInterval);

        final List<AlignmentBlock> alignmentBlocks = rec.getAlignmentBlocks();

        LocusFunction [] blockSummaryFunction = new LocusFunction[alignmentBlocks.size()];

        for (int i=0; i<alignmentBlocks.size(); i++) {
        	AlignmentBlock alignmentBlock =alignmentBlocks.get(i);
        	LocusFunction [] blockFunctions=getLocusFunctionsByBlock(alignmentBlock, overlappingGenes);
        	LocusFunction blockFunction = getLocusFunction(blockFunctions, false);
        	blockSummaryFunction[i]=blockFunction;
        }

        LocusFunction readFunction = getLocusFunction(blockSummaryFunction, false);
		return readFunction;
	}
	*/



}
