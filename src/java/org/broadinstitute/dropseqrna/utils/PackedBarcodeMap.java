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
package org.broadinstitute.dropseqrna.utils;

import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import java.util.function.BiConsumer;

/**
 * A map from barcode to a value, for barcodes that are mostly upper-case ACGT, with a much smaller memory footprint than
 * a {@code HashMap<String, V>}: with 20 million 16-base barcodes, about 20 bytes per barcode instead of about 95.
 * It is the one implementation of this kind of table, used by {@link org.broadinstitute.dropseqrna.utils.editdistance.PackedBarcodeSet}
 * to look up barcodes straight from read bases, and by {@link AbstractSplitBamClp} to remember where each cell barcode goes.
 * <p>
 * A barcode of 1 to {@link #MAX_LENGTH} bases, all upper-case ACGT, is stored as a long, 2 bits per base, with a 1 bit
 * above the first base that records the length, so that barcodes of different lengths do not collide, and the String
 * can be rebuilt exactly.  The longs and the values are two parallel arrays used as an open-addressing hash table,
 * which grows as barcodes are added, at about 12 bytes per slot with compressed object pointers (the value being
 * a pointer, so share the value objects between barcodes).  The load factor is between 0.35 and 0.7 unless the table was
 * given an expected size.
 * <p>
 * The long-keyed methods take the packed barcode without the length bit, as from {@link #pack} or
 * {@link org.broadinstitute.dropseqrna.utils.editdistance.PackedBarcodeSet#packRead}, and its length.  The String-keyed methods
 * pack the String when they can and otherwise keep it in an ordinary {@link HashMap}, so they accept any barcode.
 * <p>
 * Values must not be null (null means removed).  Not thread safe.  {@link #forEach} visits the packed barcodes first, in no particular order,
 * then the others.
 */
public class PackedBarcodeMap<V> {

    /** Returned by {@link #pack} when the barcode cannot be packed. */
    public static final long NOT_PACKABLE = -1;

    /** 2 bits per base in a long, leaving room for the length bit and keeping packed values and keys positive. */
    public static final int MAX_LENGTH = 31;

    private static final int MIN_CAPACITY_BITS = 4;
    private static final double MAX_LOAD_FACTOR = 0.7;
    // 2^64 divided by the golden ratio, rounded to an odd number.  Multiplying a key by it mixes the key's bits well,
    // so that barcodes that are close in value (ACGTA, ACGTC) do not land in neighboring slots.  See homeSlot.
    private static final long SPREAD_MULTIPLIER = 0x9E3779B97F4A7C15L;
    private static final byte[] BASE_CODE = new byte[256];
    private static final char[] BASES = {'A', 'C', 'G', 'T'};

    static {
        Arrays.fill(BASE_CODE, (byte) -1);
        BASE_CODE['A'] = 0;
        BASE_CODE['C'] = 1;
        BASE_CODE['G'] = 2;
        BASE_CODE['T'] = 3;
    }

    // A key is the packed barcode with the length bit, so it is never 0, and 0 means an empty slot.
    // A removed barcode keeps its key and has a null value (a tombstone), so that the probe sequences of the other
    // barcodes are not broken.  Growing drops the tombstones.
    private long[] keys;
    private V[] values;
    private int capacityBits;
    private int usedSlots = 0;
    private int packedSize = 0;
    // For keys that can not be packed (too long or contain N) store them here.
    private final Map<String, V> other = new HashMap<>();

    public PackedBarcodeMap() {
        this(0);
    }

    /** @param expectedPackedSize the number of barcodes to be added, if it is known, so the table is made once, with a load factor of at most 0.5. */
    @SuppressWarnings("unchecked")
    public PackedBarcodeMap(final long expectedPackedSize) {
        capacityBits = MIN_CAPACITY_BITS;
        while ((1L << capacityBits) < 2L * expectedPackedSize) {
            ++capacityBits;
        }
        keys = new long[1 << capacityBits];
        values = (V[]) new Object[1 << capacityBits];
    }

    /** @return the packed barcode, 2 bits per base, or {@link #NOT_PACKABLE} if it has a base other than upper-case ACGT or is not 1 to {@link #MAX_LENGTH} bases long. */
    public static long pack(final String barcode) {
        if (barcode.length() < 1 || barcode.length() > MAX_LENGTH) {
            return NOT_PACKABLE;
        }
        long packed = 0;
        for (int i = 0; i < barcode.length(); ++i) {
            final int code = baseCode(barcode.charAt(i));
            if (code < 0) {
                return NOT_PACKABLE;
            }
            packed = (packed << 2) | code;
        }
        return packed;
    }

    /** @return 0 to 3 for A, C, G, T, or -1 for any other character. */
    public static int baseCode(final int base) {
        return base < BASE_CODE.length ? BASE_CODE[base] : -1;
    }

    /** The number of barcodes, not counting removed ones. */
    public int size() {
        return packedSize + other.size();
    }

    /** @return the value for the barcode packed as this with this many bases, or null if there is none. */
    public V get(final long packed, final int length) {
        // An empty slot has a null value, and so does a removed barcode.
        return values[findSlot(keys, capacityBits, key(packed, length))];
    }

    /** Sets the value for the barcode packed as this with this many bases. */
    public void put(final long packed, final int length, final V value) {
        if (value == null) {
            throw new IllegalArgumentException("The value must not be null");
        }
        final long key = key(packed, length);
        final int slot = findSlot(keys, capacityBits, key);
        if (values[slot] == null) {
            // Either a new barcode, or one that was removed: only the new barcode takes another slot.
            if (keys[slot] == 0) {
                keys[slot] = key;
                ++usedSlots;
            }
            ++packedSize;
        }
        values[slot] = value;
        if (usedSlots > keys.length * MAX_LOAD_FACTOR) {
            grow();
        }
    }

    /** Removes the barcode packed as this with this many bases, so later lookups do not find it. */
    public void remove(final long packed, final int length) {
        final int slot = findSlot(keys, capacityBits, key(packed, length));
        if (values[slot] != null) {
            values[slot] = null;
            --packedSize;
        }
    }

    /** @return the value for the barcode, or null if there is none. */
    public V get(final String barcode) {
        final long packed = pack(barcode);
        return packed == NOT_PACKABLE ? other.get(barcode) : get(packed, barcode.length());
    }

    /** Sets the value for the barcode, whatever it is. */
    public void put(final String barcode, final V value) {
        final long packed = pack(barcode);
        if (packed == NOT_PACKABLE) {
            other.put(barcode, value);
        } else {
            put(packed, barcode.length(), value);
        }
    }

    /** Calls the consumer with each barcode and its value. */
    public void forEach(final BiConsumer<String, V> consumer) {
        for (int i = 0; i < keys.length; i++) {
            if (keys[i] != 0 && values[i] != null) {
                consumer.accept(unpack(keys[i]), values[i]);
            }
        }
        other.forEach(consumer);
    }

    private static long key(final long packed, final int length) {
        return packed | (1L << (2 * length));
    }

    private static String unpack(final long key) {
        final int length = (63 - Long.numberOfLeadingZeros(key)) / 2;
        final char[] chars = new char[length];
        for (int i = length - 1, shift = 0; i >= 0; i--, shift += 2) {
            chars[i] = BASES[(int) ((key >>> shift) & 3)];
        }
        return new String(chars);
    }

    /**
     * @return the slot that holds this key, or, if the table does not have it, the empty slot where it would go.
     * Starts at the key's home slot and moves to the next slot, wrapping around at the end, until it finds one or the other.
     * The table always has empty slots, because it grows before it fills up.
     */
    private static int findSlot(final long[] table, final int capacityBits, final long key) {
        final int mask = table.length - 1;
        int slot = homeSlot(key, capacityBits);
        while (table[slot] != 0 && table[slot] != key) {
            slot = (slot + 1) & mask;
        }
        return slot;
    }

    /**
     * The slot where a key goes if nothing is in the way: a number from 0 to 2^capacityBits - 1.
     * Barcodes that look alike, such as ACGTA and ACGTC, are numbers close together, and would crowd the same part of the
     * table.  Multiplying by this constant (2^64 divided by the golden ratio, an odd number whose bits are well mixed) spreads
     * them out, and the highest bits of the product are the best mixed, so they are the ones used.
     */
    private static int homeSlot(final long key, final int capacityBits) {
        return (int) ((key * SPREAD_MULTIPLIER) >>> (64 - capacityBits));
    }

    /** Makes the table twice as big and puts the barcodes in again, without the removed ones. */
    @SuppressWarnings("unchecked")
    private void grow() {
        final long[] oldKeys = keys;
        final V[] oldValues = values;
        capacityBits++;
        keys = new long[1 << capacityBits];
        values = (V[]) new Object[1 << capacityBits];
        usedSlots = 0;
        for (int i = 0; i < oldKeys.length; i++) {
            if (oldValues[i] != null) {
                final int slot = findSlot(keys, capacityBits, oldKeys[i]);
                keys[slot] = oldKeys[i];
                values[slot] = oldValues[i];
                ++usedSlots;
            }
        }
    }
}
