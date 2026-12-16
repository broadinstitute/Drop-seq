/*
 * MIT License
 *
 * Copyright 2026 Broad Institute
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
package org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.compactsort;

import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
import java.util.Map;

import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SNPBasePileUp;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SNPUMIBasePileup;
import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SortOrder;
import org.broadinstitute.dropseqrna.utils.GroupingIterator;
import org.broadinstitute.dropseqrna.utils.IntervalTagComparator;
import org.broadinstitute.dropseqrna.utils.ObjectSink;
import org.broadinstitute.dropseqrna.utils.SortingIteratorFactory;
import org.broadinstitute.dropseqrna.utils.TransformingIterator;

import htsjdk.samtools.AlignmentBlock;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.CloserUtil;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IterableOnceIterator;
import htsjdk.samtools.util.OverlapDetector;
import picard.annotation.LocusFunction;

/**
 * Builds {@link SNPUMIBasePileup}s from reads with two sorts that carry only what the pileups need ({@link SnpUmiRead}),
 * not full reads:
 * <ol>
 * <li>reads are sorted by cell, gene and UMI and grouped into UMIs;</li>
 * <li>a {@link SnpUmiAssigner} decides which reads of each UMI count towards which SNP, and those reads are sorted by
 * SNP, gene, cell and UMI in the {@link SortOrder} requested, and grouped;</li>
 * <li>each group becomes one pileup.</li>
 * </ol>
 * Reading and sorting happen when the iterator is created.
 */
public final class CompactSnpUmiPileupIterator extends IterableOnceIterator<SNPUMIBasePileup>
        implements CloseableIterator<SNPUMIBasePileup> {
    /** The default for {@code maxRecordsInRam}: compact reads are much smaller than full reads, so far more fit in memory
     * before they are written to disk. */
    public static final int MAX_RECORDS_IN_RAM = 2_000_000;

    private final GroupingIterator<SnpUmiRead> pileupGroups;
    private final CloseableIterator<SnpUmiRead> sortedReads;

    /**
     * @param reads the reads to pile up, already filtered to those that can count (cell, tags, map quality, ...)
     * @param snpIntervals the SNPs, shared with the filters that use them
     * @param dict the SNP intervals' sequence dictionary, or null to order SNPs by contig name
     * @param functionTag the tag with the read's locus function, or null if it is not wanted
     * @param cellBarcodes the cells to keep
     * @param meanGenotypeQuality the mean genotype quality of each SNP, or null
     * @param failFastThreshold quit if this many UMIs are seen without one overlapping a SNP; -1 to never quit
     * @param informativeReadSink gets each read that has a UMI and overlaps a SNP interval; may be null
     * @param maxRecordsInRam how many reads each sort keeps in memory before writing them to disk, normally {@link #MAX_RECORDS_IN_RAM}
     * @param backgroundSpill if true, both sorts sort and write their spilled chunks on another thread while the calling thread goes on adding reads
     *                        (see {@link org.broadinstitute.dropseqrna.utils.sorting.CombiningSortingCollection})
     */
    public CompactSnpUmiPileupIterator(final Iterator<SAMRecord> reads, final OverlapDetector<Interval> snpIntervals,
                                       final SAMSequenceDictionary dict, final String cellBarcodeTag, final String geneTag,
                                       final String molecularBarcodeTag, final String functionTag,
                                       final Collection<String> cellBarcodes, final Map<Interval, Double> meanGenotypeQuality,
                                       final SortOrder order, final int failFastThreshold,
                                       final ObjectSink<SAMRecord> informativeReadSink, final int maxRecordsInRam,
                                       final boolean backgroundSpill) {
        final SnpUmiRead.UmiOrder umiOrder = new SnpUmiRead.UmiOrder();
        final CloseableIterator<SnpUmiRead> sortedByUmi = SortingIteratorFactory.create(SnpUmiRead.class,
                new ReadConverter(reads, snpIntervals, cellBarcodeTag, geneTag, molecularBarcodeTag, functionTag,
                        informativeReadSink),
                umiOrder, new SnpUmiRead.Codec(dict), maxRecordsInRam, backgroundSpill, null);

        final SnpUmiAssigner assigned = new SnpUmiAssigner(new GroupingIterator<>(sortedByUmi, umiOrder), cellBarcodes,
                meanGenotypeQuality, failFastThreshold);

        final SnpUmiRead.SnpOrder snpOrder = new SnpUmiRead.SnpOrder(order, dict);
        this.sortedReads = SortingIteratorFactory.create(SnpUmiRead.class, assigned, snpOrder, new SnpUmiRead.Codec(dict),
                maxRecordsInRam, backgroundSpill, null);
        this.pileupGroups = new GroupingIterator<>(sortedReads, snpOrder);
    }

    @Override
    public boolean hasNext() {
        return pileupGroups.hasNext();
    }

    @Override
    public SNPUMIBasePileup next() {
        final List<SnpUmiRead> reads = pileupGroups.next();
        final SnpUmiRead first = reads.get(0);
        // the SNP as it was encoded in the SNP interval tag, which is what pileups have always been given.
        final Interval snp = IntervalTagComparator.fromString(IntervalTagComparator.toString(first.snp()));
        final SNPUMIBasePileup pileup = new SNPUMIBasePileup(snp, first.gene, first.cell, first.umi);
        for (final SnpUmiRead r : reads) {
            if (r.hasBase()) pileup.addBaseAndQuality(r.base(), r.quality());
            if (r.function != null) pileup.addLocusFunction(r.function);
        }
        return pileup;
    }

    @Override
    public void close() {
        CloserUtil.close(sortedReads);
    }

    /**
     * Turns each read into a {@link SnpUmiRead} before the first sort, so the sorts do not carry full reads.  The read's SNPs
     * and its base and quality at each are found here, once, from the full read.
     * <p>A read that has a UMI and overlaps a SNP interval is also given to the optional sink, which is how the informative
     * reads are written out without keeping them through the sorts.
     */
    private static final class ReadConverter extends TransformingIterator<SAMRecord, SnpUmiRead>
            implements CloseableIterator<SnpUmiRead> {
        private final OverlapDetector<Interval> snpIntervals;
        private final String cellBarcodeTag;
        private final String geneTag;
        private final String molecularBarcodeTag;
        private final String functionTag;
        private final ObjectSink<SAMRecord> informativeReadSink;
        /** Cells and genes are a small set repeated by every read, so reads share one String for each. */
        private final Map<String, String> canonical = new HashMap<>();

        ReadConverter(final Iterator<SAMRecord> reads, final OverlapDetector<Interval> snpIntervals,
                      final String cellBarcodeTag, final String geneTag, final String molecularBarcodeTag,
                      final String functionTag, final ObjectSink<SAMRecord> informativeReadSink) {
            super(reads);
            this.snpIntervals = snpIntervals;
            this.cellBarcodeTag = cellBarcodeTag;
            this.geneTag = geneTag;
            this.molecularBarcodeTag = molecularBarcodeTag;
            this.functionTag = functionTag;
            this.informativeReadSink = informativeReadSink;
        }

        @Override
        public SnpUmiRead next() {
            final SAMRecord r = underlyingIterator.next();
            final Interval[] snps = overlappedSnps(r);
            if (informativeReadSink != null && snps.length > 0)
                informativeReadSink.add(r);

            // the read's base and quality at each SNP's start; base 0 when it has no aligned base there.
            final byte[] bases = new byte[snps.length];
            final byte[] qualities = new byte[snps.length];
            for (int i = 0; i < snps.length; i++) {
                final byte[] baseAndQuality = SNPBasePileUp.getBaseAndQualityOverlappingPosition(r, snps[i].getStart());
                if (baseAndQuality.length > 0) {
                    bases[i] = baseAndQuality[0];
                    qualities[i] = baseAndQuality[1];
                }
            }

            final String functionValue = functionTag == null ? null : r.getStringAttribute(functionTag);
            final LocusFunction function = functionValue == null ? null : LocusFunction.valueOf(functionValue);
            return new SnpUmiRead(canonical(r.getStringAttribute(cellBarcodeTag)), canonical(r.getStringAttribute(geneTag)),
                    r.getStringAttribute(molecularBarcodeTag), function, snps, bases, qualities);
        }

        /**
         * @return the distinct SNPs that any alignment block of the read overlaps, in the order they were found.
         * A read spliced across a SNP overlaps it by span but not by block, so it does not count.
         */
        private Interval[] overlappedSnps(final SAMRecord r) {
            List<Interval> found = null;
            for (final AlignmentBlock b : r.getAlignmentBlocks()) {
                final int start = b.getReferenceStart();
                final int end = start + b.getLength() - 1;
                final Interval blockInterval = new Interval(r.getReferenceName(), start, end);
                for (final Interval snp : snpIntervals.getOverlaps(blockInterval)) {
                    if (found == null) found = new ArrayList<>(2);
                    if (!found.contains(snp)) found.add(snp);
                }
            }
            return found == null ? new Interval[0] : found.toArray(new Interval[0]);
        }

        private String canonical(final String s) {
            if (s == null) return null;
            final String existing = canonical.putIfAbsent(s, s);
            return existing == null ? s : existing;
        }

        @Override
        public void close() {
            CloserUtil.close(underlyingIterator);
        }
    }
}
