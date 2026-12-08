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
package org.broadinstitute.dropseqrna.utils.editdistance;

import org.broadinstitute.dropseqrna.utils.BaseRange;
import org.broadinstitute.dropseqrna.utils.PackedBarcodeMap;

import java.util.ArrayList;
import java.util.Collection;
import java.util.List;

/**
 * A set of equal-length ACGT-only barcodes, stored as 2-bit-packed longs in a {@link PackedBarcodeMap}, so that a barcode
 * can be looked up straight from read bases, and its edit-distance-1 neighbors can be looked up, without creating any
 * Strings.  Each lookup returns the String that was passed to {@link #build}, which is typically interned by the caller.
 * <p>
 * Used by {@link org.broadinstitute.dropseqrna.beadsynthesis.BarcodeCorrector} and by the edit distance 1 collapse of large groups as a fast path.  A barcode that cannot be packed (a base other than upper-case ACGT,
 * or a range that runs past the end of the read) is reported as {@link #NOT_PACKABLE}, and the caller falls back to
 * its String-based logic, so the results are the same as that logic gives.
 */
public class PackedBarcodeSet {
    /** Returned by {@link #packRead} when the barcode cannot be packed. */
    public static final long NOT_PACKABLE = PackedBarcodeMap.NOT_PACKABLE;

    /** 2 bits per base in a long, leaving the top bit free so packed values are never negative. */
    static final int MAX_LENGTH = PackedBarcodeMap.MAX_LENGTH;

    /**
     * For each base code, the codes of the three other bases, in the same order as the {@code gct, agt, act, acg}
     * arrays in BarcodeCorrector, so that this search visits candidates in the same order as the String-based one.
     * That order almost never changes a result (a tie for the best likelihood cannot reach the default
     * LIKELIHOOD_RATIO, and summation order only matters at the last bit), but keeping it makes the two searches
     * identical by construction.
     */
    private static final int[][] OTHER_BASE_CODES = {
            {2, 1, 3}, // A -> G, C, T
            {0, 2, 3}, // C -> A, G, T
            {0, 1, 3}, // G -> A, C, T
            {0, 1, 2}  // T -> A, C, G
    };

    private final int barcodeLength;
    private final PackedBarcodeMap<String> map;

    private PackedBarcodeSet(final int barcodeLength, final int numBarcodes) {
        this.barcodeLength = barcodeLength;
        this.map = new PackedBarcodeMap<>(numBarcodes);
    }

    /**
     * @param barcodes distinct barcodes
     * @param barcodeLength the length that every barcode must have
     * @return a set, or null if the fast path cannot represent these barcodes: length out of range, a barcode of a
     * different length, or a base other than upper-case ACGT.
     */
    public static PackedBarcodeSet build(final Collection<String> barcodes, final int barcodeLength) {
        if (barcodeLength < 1 || barcodeLength > MAX_LENGTH) {
            return null;
        }
        final PackedBarcodeSet ret = new PackedBarcodeSet(barcodeLength, barcodes.size());
        for (final String barcode : barcodes) {
            if (barcode.length() != barcodeLength) {
                return null;
            }
            final long packed = PackedBarcodeMap.pack(barcode);
            if (packed == NOT_PACKABLE) {
                return null;
            }
            ret.map.put(packed, barcodeLength, barcode);
        }
        return ret;
    }

    /**
     * Pack the barcode that is the concatenation of the ranges of the bases.
     * @param bases read bases, as in {@link htsjdk.samtools.SAMRecord#getReadBases()}
     * @return the packed barcode, or {@link #NOT_PACKABLE} if a range runs past the end of the bases or a base is not
     * upper-case ACGT.
     */
    public static long packRead(final List<BaseRange> ranges, final byte[] bases) {
        long packed = 0;
        for (final BaseRange range : ranges) {
            if (range.getEnd() > bases.length) {
                return NOT_PACKABLE;
            }
            for (int i = range.getStart() - 1; i < range.getEnd(); ++i) {
                final int code = PackedBarcodeMap.baseCode(bases[i] & 0xff);
                if (code < 0) {
                    return NOT_PACKABLE;
                }
                packed = (packed << 2) | code;
            }
        }
        return packed;
    }

    /** @return the member that was packed as this value, or null if there is none. */
    public String get(final long packed) {
        return map.get(packed, barcodeLength);
    }

    /**
     * @return the members that differ from this barcode at exactly one position, ordered by position and then by the
     * order of the other three bases, as BarcodeCorrector's String-based search orders them.
     */
    public List<String> getEd1Matches(final long packed) {
        final List<String> ret = new ArrayList<>();
        for (int i = 0; i < barcodeLength; ++i) {
            final int shift = 2 * (barcodeLength - 1 - i);
            final int original = (int) ((packed >>> shift) & 3);
            final long cleared = packed & ~(3L << shift);
            for (final int other : OTHER_BASE_CODES[original]) {
                final String match = get(cleared | ((long) other << shift));
                if (match != null) {
                    ret.add(match);
                }
            }
        }
        return ret;
    }

    /** Remove a member, so later lookups no longer find it. */
    public void remove(final long packed) {
        map.remove(packed, barcodeLength);
    }

    /**
     * @return the packed barcode, or {@link #NOT_PACKABLE} if it is longer than this set's barcodes can be, or has a
     * base other than upper-case ACGT.
     */
    public static long pack(final String barcode) {
        return PackedBarcodeMap.pack(barcode);
    }
}
