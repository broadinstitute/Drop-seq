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
package org.broadinstitute.dropseqrna.utils.io;

import htsjdk.samtools.util.RuntimeIOException;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;

public class TabDelimitedColumnsTest {
    private static final File FILE = new File("report.txt");

    @Test
    public void testColumnsInAnyOrderWithExtraColumnsAround() {
        // Wanted columns are not in file order, there are unused columns before, between and after, and an empty field
        final TabDelimitedColumns columns = new TabDelimitedColumns("X\tC\tY\tA\tZ\tB\tW", FILE, "A", "B", "C");
        final TabDelimitedColumns.Fields fields = columns.split("1\tcc\t\taa\t4\tbb\t7");
        Assert.assertEquals(fields.get(0), "aa");
        Assert.assertEquals(fields.get(1), "bb");
        Assert.assertEquals(fields.get(2), "cc");
    }

    @Test
    public void testLastColumnOfLineAndEmptyLastField() {
        final TabDelimitedColumns columns = new TabDelimitedColumns("A\tB", FILE, "B", "A");
        Assert.assertEquals(columns.split("a\tb").get(0), "b");
        Assert.assertEquals(columns.split("a\tb").get(1), "a");
        Assert.assertEquals(columns.split("a\t").get(0), "");
    }

    @Test
    public void testErrors() {
        Assert.assertThrows(RuntimeIOException.class, () -> new TabDelimitedColumns("A\tB", FILE, "C"));
        final TabDelimitedColumns columns = new TabDelimitedColumns("A\tB\tC", FILE, "C");
        Assert.assertThrows(RuntimeIOException.class, () -> columns.split("a\tb"));
    }
}
