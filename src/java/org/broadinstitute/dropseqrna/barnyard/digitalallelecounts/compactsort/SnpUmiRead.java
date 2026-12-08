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

import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.util.Comparator;
import java.util.HashMap;
import java.util.Map;

import org.broadinstitute.dropseqrna.barnyard.digitalallelecounts.SortOrder;
import org.broadinstitute.dropseqrna.utils.readiterators.umisort.UMISortCodecIO;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.SortingCollection;
import picard.annotation.LocusFunction;

/**
 * The part of a read that SNP-by-UMI pileups need, sorted in place of the full read: the cell, gene and UMI, the read's
 * locus function, and the read's base and base quality at each SNP it overlaps.
 * <p>Reads are sorted twice.  For the first sort a read carries every SNP its alignment blocks overlap, in the order they
 * were found.  Once the reads of a UMI have been assigned to SNPs, {@link #narrowTo} gives the read for exactly one SNP, and
 * the second sort and the pileups use {@link #snp()}, {@link #base()} and {@link #quality()}.
 */
final class SnpUmiRead {
    private static final Interval[] NO_SNPS = new Interval[0];
    private static final byte[] NO_BYTES = new byte[0];
    /** How {@link org.broadinstitute.dropseqrna.utils.IntervalTagComparator} encodes an interval that has no name. */
    private static final String NO_NAME = ".";

    final String cell;
    /** The gene tag value.  Until the reads of a UMI are split by gene it can be a comma separated list. */
    final String gene;
    final String umi;
    /** The read's locus function, or null if there is none. */
    final LocusFunction function;
    /** The distinct SNPs the read overlaps.  Not to be modified. */
    final Interval[] snps;
    /** The read's base at each SNP's start, or 0 when it has no aligned base there. */
    private final byte[] bases;
    private final byte[] qualities;

    SnpUmiRead(final String cell, final String gene, final String umi, final LocusFunction function,
               final Interval[] snps, final byte[] bases, final byte[] qualities) {
        this.cell = cell;
        this.gene = gene;
        this.umi = umi;
        this.function = function;
        this.snps = snps.length == 0 ? NO_SNPS : snps;
        this.bases = bases.length == 0 ? NO_BYTES : bases;
        this.qualities = qualities.length == 0 ? NO_BYTES : qualities;
    }

    /** A copy assigned to a single gene. */
    SnpUmiRead withGene(final String newGene) {
        return new SnpUmiRead(cell, newGene, umi, function, snps, bases, qualities);
    }

    /**
     * The read for one SNP.  A read of the UMI that does not overlap the SNP (it shares the UMI with reads that do) has no base.
     */
    SnpUmiRead narrowTo(final Interval snp) {
        byte base = 0;
        byte quality = 0;
        for (int i = 0; i < snps.length; i++) {
            if (snps[i].equals(snp)) {
                base = bases[i];
                quality = qualities[i];
                break;
            }
        }
        return new SnpUmiRead(cell, gene, umi, function, new Interval[] {snp}, new byte[] {base}, new byte[] {quality});
    }

    /** @return the SNP of a read made by {@link #narrowTo} */
    Interval snp() {
        requireOneSnp();
        return snps[0];
    }

    byte base() {
        requireOneSnp();
        return bases[0];
    }

    byte quality() {
        requireOneSnp();
        return qualities[0];
    }

    boolean hasBase() {
        return base() != 0;
    }

    private void requireOneSnp() {
        if (snps.length != 1)
            throw new IllegalStateException("The read has " + snps.length + " SNPs; narrowTo picks one: " + this);
    }

    @Override
    public String toString() {
        return "SnpUmiRead{cell=" + cell + ", gene=" + gene + ", umi=" + umi + ", function=" + function +
                ", snps=" + snps.length + "}";
    }

    /** Cell, gene and UMI strings are shared between reads, so identity usually settles equality without comparing characters. */
    private static int compareStrings(final String a, final String b) {
        return a == b ? 0 : a.compareTo(b);
    }

    /**
     * Orders two SNPs exactly as {@link org.broadinstitute.dropseqrna.utils.IntervalTagComparator} orders the SNP tag: by
     * sequence dictionary index (or contig name without a dictionary), then start, then end, then the encoded name.
     */
    private static int compareSnp(final Interval a, final Interval b, final SAMSequenceDictionary dict) {
        int result = 0;
        if (!a.getContig().equals(b.getContig()))
            result = dict == null ? a.getContig().compareTo(b.getContig())
                    : dict.getSequenceIndex(a.getContig()) - dict.getSequenceIndex(b.getContig());
        if (result != 0) return result;
        result = a.getStart() == b.getStart() ? a.getEnd() - b.getEnd() : a.getStart() - b.getStart();
        if (result != 0) return result;
        return nameToken(a).compareTo(nameToken(b));
    }

    private static String nameToken(final Interval snp) {
        return snp.getName() == null ? NO_NAME : snp.getName();
    }

    /** Orders reads by cell, then gene, then UMI: the order that puts all the reads of a UMI together. */
    static final class UmiOrder implements Comparator<SnpUmiRead> {
        @Override
        public int compare(final SnpUmiRead a, final SnpUmiRead b) {
            int result = compareStrings(a.cell, b.cell);
            if (result != 0) return result;
            result = compareStrings(a.gene, b.gene);
            if (result != 0) return result;
            return compareStrings(a.umi, b.umi);
        }
    }

    /** Orders reads that have been narrowed to one SNP by SNP, gene, cell and UMI in the order a {@link SortOrder} asks for. */
    static final class SnpOrder implements Comparator<SnpUmiRead> {
        private final SortOrder order;
        private final SAMSequenceDictionary dict;

        /**
         * @param order which of SNP, cell and gene comes first; the UMI is always last
         * @param dict the SNP intervals' sequence dictionary, or null to order SNP contigs by name
         */
        SnpOrder(final SortOrder order, final SAMSequenceDictionary dict) {
            if (order == null) throw new IllegalArgumentException("A sort order is required");
            this.order = order;
            this.dict = dict;
        }

        @Override
        public int compare(final SnpUmiRead a, final SnpUmiRead b) {
            int result;
            switch (order) {
                case SNP_GENE:
                    result = compareSnp(a.snp(), b.snp(), dict);
                    if (result != 0) return result;
                    result = compareStrings(a.gene, b.gene);
                    if (result != 0) return result;
                    result = compareStrings(a.cell, b.cell);
                    break;
                case SNP_CELL:
                    result = compareSnp(a.snp(), b.snp(), dict);
                    if (result != 0) return result;
                    result = compareStrings(a.cell, b.cell);
                    if (result != 0) return result;
                    result = compareStrings(a.gene, b.gene);
                    break;
                case CELL_SNP:
                    result = compareStrings(a.cell, b.cell);
                    if (result != 0) return result;
                    result = compareSnp(a.snp(), b.snp(), dict);
                    if (result != 0) return result;
                    result = compareStrings(a.gene, b.gene);
                    break;
                default:
                    throw new IllegalArgumentException("Sort order " + order + " unsupported");
            }
            if (result != 0) return result;
            return compareStrings(a.umi, b.umi);
        }
    }

    /** Spill file codec for both sorts.  Fixed fields and varints; no BAM record encoding. */
    static final class Codec implements SortingCollection.Codec<SnpUmiRead> {
        private static final LocusFunction[] FUNCTIONS = LocusFunction.values();
        private static final int HAS_FUNCTION = 1;
        private static final int NEGATIVE_STRAND = 1;
        private static final int HAS_NAME = 2;

        private final SAMSequenceDictionary dict;
        /** Cells and genes are a small set repeated by every read, so reads share one String for each. */
        private final Map<String, String> canonical = new HashMap<>();
        private DataOutputStream out;
        private DataInputStream in;

        /** @param dict the SNP intervals' sequence dictionary; contigs it has are written as an index.  May be null. */
        Codec(final SAMSequenceDictionary dict) {
            this.dict = dict;
        }

        @Override
        public void setOutputStream(final OutputStream os) {
            this.out = new DataOutputStream(os);
        }

        @Override
        public void setInputStream(final InputStream is) {
            this.in = new DataInputStream(is);
        }

        @Override
        public void encode(final SnpUmiRead r) {
            try {
                out.writeByte(r.function != null ? HAS_FUNCTION : 0);
                UMISortCodecIO.writeString(out, r.cell);
                UMISortCodecIO.writeString(out, r.gene);
                UMISortCodecIO.writeString(out, r.umi);
                if (r.function != null) out.writeByte(r.function.ordinal());
                UMISortCodecIO.writeVarInt(out, r.snps.length);
                for (int i = 0; i < r.snps.length; i++) {
                    writeInterval(r.snps[i]);
                    out.writeByte(r.bases[i]);
                    out.writeByte(r.qualities[i]);
                }
            } catch (IOException e) {
                throw UMISortCodecIO.wrap(e);
            }
        }

        @Override
        public SnpUmiRead decode() {
            try {
                final int flags = in.read();
                if (flags == -1) return null;
                final String cell = canonical(UMISortCodecIO.readString(in));
                final String gene = canonical(UMISortCodecIO.readString(in));
                final String umi = UMISortCodecIO.readString(in);
                final LocusFunction function = (flags & HAS_FUNCTION) != 0 ? FUNCTIONS[in.readUnsignedByte()] : null;
                final int n = UMISortCodecIO.readVarInt(in);
                final Interval[] snps = new Interval[n];
                final byte[] bases = new byte[n];
                final byte[] qualities = new byte[n];
                for (int i = 0; i < n; i++) {
                    snps[i] = readInterval();
                    bases[i] = in.readByte();
                    qualities[i] = in.readByte();
                }
                return new SnpUmiRead(cell, gene, umi, function, snps, bases, qualities);
            } catch (IOException e) {
                throw UMISortCodecIO.wrap(e);
            }
        }

        /** The contig is written as its dictionary index plus one when the dictionary has it, else as 0 followed by the name. */
        private void writeInterval(final Interval interval) throws IOException {
            final int contigIndex = dict == null ? -1 : dict.getSequenceIndex(interval.getContig());
            UMISortCodecIO.writeVarInt(out, contigIndex + 1);
            if (contigIndex < 0) UMISortCodecIO.writeString(out, interval.getContig());
            UMISortCodecIO.writeVarInt(out, interval.getStart());
            UMISortCodecIO.writeVarInt(out, interval.getEnd());
            int flags = 0;
            if (interval.isNegativeStrand()) flags |= NEGATIVE_STRAND;
            if (interval.getName() != null) flags |= HAS_NAME;
            out.writeByte(flags);
            if (interval.getName() != null) UMISortCodecIO.writeString(out, interval.getName());
        }

        private Interval readInterval() throws IOException {
            final int contigPlusOne = UMISortCodecIO.readVarInt(in);
            final String contig = contigPlusOne == 0 ? UMISortCodecIO.readString(in) : dict.getSequence(contigPlusOne - 1).getSequenceName();
            final int start = UMISortCodecIO.readVarInt(in);
            final int end = UMISortCodecIO.readVarInt(in);
            final int flags = in.readUnsignedByte();
            final String name = (flags & HAS_NAME) != 0 ? UMISortCodecIO.readString(in) : null;
            return new Interval(contig, start, end, (flags & NEGATIVE_STRAND) != 0, name);
        }

        private String canonical(final String s) {
            final String existing = canonical.putIfAbsent(s, s);
            return existing == null ? s : existing;
        }

        @Override
        public SortingCollection.Codec<SnpUmiRead> clone() {
            return new Codec(dict);
        }
    }
}
