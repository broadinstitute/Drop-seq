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

import java.util.Arrays;
import java.util.Collections;
import java.util.List;

public class ConsistentOrderTest {
    @Test
    public void testIdenticalAndMissingItems() {
        Assert.assertEquals(ConsistentOrder.merge(Arrays.asList(Arrays.asList("chr1", "chr2", "chr10"), Arrays.asList("chr1", "chr2", "chr10"))),
                Arrays.asList("chr1", "chr2", "chr10"));
        // The second list lacks chr2 and the third chr1; the result keeps every list's order
        Assert.assertEquals(ConsistentOrder.merge(Arrays.asList(Arrays.asList("chr1", "chr2", "chr10", "chrX"),
                        Arrays.asList("chr1", "chr10"), Arrays.asList("chr2", "chr10", "chrX", "chrY"))),
                Arrays.asList("chr1", "chr2", "chr10", "chrX", "chrY"));
        // The first list decides nothing about chr3, which is met first in the second list
        Assert.assertEquals(ConsistentOrder.merge(Arrays.asList(Arrays.asList("a", "c"), Arrays.asList("a", "b", "c"))),
                Arrays.asList("a", "b", "c"));
        Assert.assertEquals(ConsistentOrder.merge(Collections.<List<String>>emptyList()), Collections.emptyList());
    }

    /** Items that no list orders keep the order in which they were met. */
    @Test
    public void testUnorderedItemsKeepFirstMetOrder() {
        Assert.assertEquals(ConsistentOrder.merge(Arrays.asList(Arrays.asList("b"), Arrays.asList("a"), Arrays.asList("c"))),
                Arrays.asList("b", "a", "c"));
    }

    @Test(expectedExceptions = IllegalArgumentException.class)
    public void testDisagreement() {
        ConsistentOrder.merge(Arrays.asList(Arrays.asList("chr1", "chr2"), Arrays.asList("chr2", "chr1")));
    }
}
