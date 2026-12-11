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

public class TabDelimitedLineTest {
    private static final File FILE = new File("report.txt");

    @Test
    public void testFieldAndCountFields() {
        final String line = "a\tbb\t\tdddd";
        Assert.assertEquals(TabDelimitedLine.countFields(line), 4);
        Assert.assertEquals(TabDelimitedLine.field(line, 0), "a");
        Assert.assertEquals(TabDelimitedLine.field(line, 1), "bb");
        // An empty field, which is not the same as a missing one
        Assert.assertEquals(TabDelimitedLine.field(line, 2), "");
        Assert.assertEquals(TabDelimitedLine.field(line, 3), "dddd");
        Assert.assertEquals(TabDelimitedLine.countFields("single"), 1);
        Assert.assertEquals(TabDelimitedLine.field("single", 0), "single");
        Assert.assertEquals(TabDelimitedLine.countFields("a\t"), 2);
        Assert.assertEquals(TabDelimitedLine.field("a\t", 1), "");
    }

    @Test(expectedExceptions = IllegalArgumentException.class)
    public void testFieldPastEndOfLine() {
        TabDelimitedLine.field("a\tb", 2);
    }

    @Test
    public void testHeaderChecks() {
        final String header = "CELL_BARCODE\tGENE\tNUM_OBS";
        TabDelimitedLine.requireFirstField(header, "CELL_BARCODE", FILE);
        TabDelimitedLine.requireFirstField("CELL_BARCODE", "CELL_BARCODE", FILE);
        Assert.assertEquals(TabDelimitedLine.columnIndex(header, "NUM_OBS", FILE), 2);
        Assert.assertThrows(RuntimeIOException.class, () -> TabDelimitedLine.requireFirstField(header, "GENE", FILE));
        Assert.assertThrows(RuntimeIOException.class, () -> TabDelimitedLine.requireFirstField("", "CELL_BARCODE", FILE));
        Assert.assertThrows(RuntimeIOException.class, () -> TabDelimitedLine.columnIndex(header, "MISSING", FILE));
    }

    @Test
    public void testLeadingFields() {
        Assert.assertEquals(TabDelimitedLine.leadingFields("a\tbb\t\tdd", 2), new String[]{"a", "bb"});
        Assert.assertEquals(TabDelimitedLine.leadingFields("a\tbb\t\tdd", 4), new String[]{"a", "bb", "", "dd"});
        Assert.assertEquals(TabDelimitedLine.leadingFields("a\tbb", 2), new String[]{"a", "bb"});
        Assert.assertEquals(TabDelimitedLine.leadingFields("only", 1), new String[]{"only"});
        Assert.assertThrows(IllegalArgumentException.class, () -> TabDelimitedLine.leadingFields("a\tbb", 3));
    }
}
