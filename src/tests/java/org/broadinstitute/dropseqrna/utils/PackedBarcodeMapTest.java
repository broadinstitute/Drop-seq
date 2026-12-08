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

import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Random;
import java.util.Set;

public class PackedBarcodeMapTest {

    /** Compared with a HashMap through growth, with lengths 1 to 31, and with barcodes that cannot be packed. */
    @Test
    public void testSameAsHashMap() {
        final Random random = new Random(42);
        final PackedBarcodeMap<Integer> map = new PackedBarcodeMap<>();
        final Map<String, Integer> expected = new HashMap<>();
        for (int i = 0; i < 200_000; i++) {
            final int length = i % 50 == 0 ? 1 + random.nextInt(40) : 16;
            final StringBuilder sb = new StringBuilder();
            for (int j = 0; j < length; j++) {
                sb.append("ACGT".charAt(random.nextInt(4)));
            }
            if (i % 1000 == 0) {
                sb.setCharAt(0, 'N'); // not packable
            }
            if (i % 1001 == 0) {
                sb.setCharAt(0, 'a'); // lower case is not packable either
            }
            final String barcode = sb.toString();
            Assert.assertEquals(map.get(barcode), expected.get(barcode));
            map.put(barcode, i);
            expected.put(barcode, i); // a repeated barcode is overwritten
        }
        Assert.assertEquals(map.size(), expected.size());
        final Map<String, Integer> actual = new HashMap<>();
        map.forEach((barcode, value) -> Assert.assertNull(actual.put(barcode, value)));
        Assert.assertEquals(actual, expected);
        expected.forEach((barcode, value) -> Assert.assertEquals(map.get(barcode), value));
    }

    /** A leading A is all zero bits, so only the length marker tells "A" from "AA", and the empty string must work. */
    @Test
    public void testLeadingAsAndEmpty() {
        final PackedBarcodeMap<Integer> map = new PackedBarcodeMap<>();
        map.put("A", 1);
        map.put("AA", 2);
        map.put("", 3);
        Assert.assertEquals(map.get("A"), Integer.valueOf(1));
        Assert.assertEquals(map.get("AA"), Integer.valueOf(2));
        Assert.assertEquals(map.get(""), Integer.valueOf(3));
        Assert.assertEquals(map.get("AAA"), null);
    }

    /** A removed barcode is not found or visited, can be added again, and does not count, also across growth. */
    @Test
    public void testRemove() {
        final PackedBarcodeMap<String> map = new PackedBarcodeMap<>();
        final Random random = new Random(7);
        final Set<String> kept = new HashSet<>();
        for (int i = 0; i < 50_000; i++) {
            final String barcode = Long.toString(random.nextLong() >>> 3, 4).replace('0', 'A').replace('1', 'C').replace('2', 'G').replace('3', 'T');
            final long packed = PackedBarcodeMap.pack(barcode);
            map.put(packed, barcode.length(), barcode);
            if (i % 3 == 0) {
                map.remove(packed, barcode.length());
                Assert.assertNull(map.get(barcode));
                kept.remove(barcode);
            } else {
                kept.add(barcode);
            }
        }
        Assert.assertEquals(map.size(), kept.size());
        final Set<String> visited = new HashSet<>();
        map.forEach((barcode, value) -> {
            Assert.assertEquals(value, barcode);
            visited.add(barcode);
        });
        Assert.assertEquals(visited, kept);
        map.put("ACGT", "x");
        map.remove(PackedBarcodeMap.pack("ACGT"), 4);
        map.put("ACGT", "y");
        Assert.assertEquals(map.get("ACGT"), "y");
    }
}
