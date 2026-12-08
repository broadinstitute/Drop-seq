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

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Map;
import java.util.Queue;
import java.util.Set;

import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SNPUMICellReadIteratorWrapper;

import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.Log;

/**
 * Takes the reads of each UMI (all the reads of one cell, gene and molecular barcode), decides which count towards which SNP,
 * and returns them one at a time, each narrowed to its SNP.
 * <ul>
 * <li>Reads of a cell that is not in the cell list, or with no gene, are dropped.</li>
 * <li>A read tagged with several genes becomes one read per gene.</li>
 * <li>If no read overlaps a SNP the UMI is dropped.  If the reads overlap one SNP, all the reads of the UMI go to it.</li>
 * <li>If they overlap several, one SNP is chosen by {@link SNPUMICellReadIteratorWrapper#chooseSnp} (best mean genotype
 * quality, then most reads, then lowest position), and only the reads that overlap it are kept.  Without genotype qualities, a copy of each read goes to every SNP it overlaps.</li>
 * </ul>
 * This is the same logic as {@link org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SNPUMICellReadIteratorWrapper}
 * applies to full reads.
 */
final class SnpUmiAssigner implements Iterator<SnpUmiRead> {
    private static final Log log = Log.getInstance(SnpUmiAssigner.class);

    private final Iterator<List<SnpUmiRead>> umis;
    private final Set<String> cellBarcodeList;
    private final Map<Interval, Double> meanGenotypeQuality;
    private final int failFastThreshold;
    private final Queue<SnpUmiRead> output = new ArrayDeque<>();
    private int recordsPass = 0;
    private int recordsTotal = 0;
    private boolean isLogged = false;

    /**
     * @param umis the reads grouped by cell, gene and UMI
     * @param cellBarcodeList the cells to keep
     * @param meanGenotypeQuality the mean genotype quality of each SNP, used to pick one SNP when a UMI overlaps several; may be null
     * @param failFastThreshold quit if this many UMIs are seen without one overlapping a SNP; -1 to never quit
     */
    SnpUmiAssigner(final Iterator<List<SnpUmiRead>> umis, final Collection<String> cellBarcodeList,
                   final Map<Interval, Double> meanGenotypeQuality, final int failFastThreshold) {
        if (meanGenotypeQuality == null)
            log.warn("No Mean Genotype Quality supplied, will not filter multiple variants on the same UMI");
        this.umis = umis;
        this.cellBarcodeList = new HashSet<>(cellBarcodeList);
        this.meanGenotypeQuality = meanGenotypeQuality;
        this.failFastThreshold = failFastThreshold;
    }

    @Override
    public boolean hasNext() {
        while (output.isEmpty() && umis.hasNext())
            assign(umis.next());
        final boolean hasNext = !output.isEmpty();
        if (!hasNext && !isLogged) {
            log.info(String.format("UMIs that overlap at least one SNP [%d] of total UMIs [%d] ", recordsPass, recordsTotal));
            isLogged = true;
        }
        return hasNext;
    }

    @Override
    public SnpUmiRead next() {
        hasNext();
        return output.remove();
    }

    /** Queues the reads of one UMI that count, each narrowed to its SNP. */
    private void assign(final List<SnpUmiRead> umiReads) {
        final SnpUmiRead first = umiReads.get(0);
        // reads from other cells are ignored, as are reads that have no gene.
        if (cellBarcodeList != null && !cellBarcodeList.contains(first.cell))
            return;
        if (first.gene == null)
            return;
        final List<SnpUmiRead> reads = splitByGene(umiReads);

        checkFastFail();
        recordsTotal++;

        // A read's SNPs are distinct, so a read is added to each SNP's list at most once.
        final Map<Interval, List<SnpUmiRead>> snpToReads = new HashMap<>();
        for (final SnpUmiRead r : reads)
            for (final Interval snp : r.snps)
                snpToReads.computeIfAbsent(snp, k -> new ArrayList<>()).add(r);

        if (snpToReads.isEmpty())
            return;
        recordsPass++;

        // A single SNP: every read of the UMI goes to it.
        if (snpToReads.size() == 1) {
            final Interval snp = snpToReads.keySet().iterator().next();
            for (final SnpUmiRead r : reads) output.add(r.narrowTo(snp));
            return;
        }

        // Several SNPs: pick the best one, and the reads that support it.
        if (meanGenotypeQuality != null) {
            final Interval best = SNPUMICellReadIteratorWrapper.chooseSnp(snpToReads, meanGenotypeQuality);
            for (final SnpUmiRead r : snpToReads.get(best)) output.add(r.narrowTo(best));
            return;
        }

        // No qualities to choose with: one copy of each read for each SNP that touches it.
        for (final Map.Entry<Interval, List<SnpUmiRead>> e : snpToReads.entrySet())
            for (final SnpUmiRead r : e.getValue()) output.add(r.narrowTo(e.getKey()));
    }

    /** One read per gene: a read that maps to several genes (usually intron/intron pairs) is copied for each. */
    private static List<SnpUmiRead> splitByGene(final List<SnpUmiRead> umiReads) {
        final List<SnpUmiRead> result = new ArrayList<>(umiReads.size());
        for (final SnpUmiRead r : umiReads) {
            final String[] genes = r.gene.split(",");
            if (genes.length == 1) {
                result.add(r);
            } else {
                for (final String g : genes) result.add(r.withGene(g));
            }
        }
        return result;
    }

    private void checkFastFail() {
        if (this.failFastThreshold != -1 && this.recordsTotal >= this.failFastThreshold & this.recordsPass == 0) {
            final String msg = String.format("Did not encounter any transcribed SNPs after testing [%d] UMIs", this.failFastThreshold);
            log.error(msg);
            throw new IllegalStateException();
        }
    }
}
