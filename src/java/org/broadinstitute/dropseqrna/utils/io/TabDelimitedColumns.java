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

import java.io.File;
import java.util.Arrays;
import java.util.List;

/**
 * Splits the lines of a tab-delimited report that has a header, into the fields of some of its columns, which are named
 * in the header.  Cheaper than a general parser: the line is scanned once, up to the end of the last column that is
 * wanted, no map is built, and a field becomes a {@link String} only when it is asked for, so a consumer that
 * rejects a line from its first field does not pay for the others.
 * <p>
 * Thread safe: the instance holds only the column positions, so one instance can convert lines on any thread of a
 * {@link ReadAheadTextFile} executor.
 */
public final class TabDelimitedColumns {
    private static final char TAB = '\t';

    private final int[] columns;
    private final int lastColumn;

    /**
     * @param header the header line of the report
     * @param file the report, for the error message
     * @param columnNames the columns wanted, which can be in any order in the report.  {@link Fields#get} takes the
     *                    index of a name in this list.
     * @throws RuntimeIOException if the header has no such column
     */
    public TabDelimitedColumns(final String header, final File file, final String... columnNames) {
        final List<String> headerFields = Arrays.asList(header.split("\\t", -1));
        columns = new int[columnNames.length];
        int last = 0;
        for (int i = 0; i < columnNames.length; i++) {
            columns[i] = headerFields.indexOf(columnNames[i]);
            if (columns[i] < 0) {
                throw new RuntimeIOException("No " + columnNames[i] + " column in " + file.getAbsolutePath());
            }
            last = Math.max(last, columns[i]);
        }
        lastColumn = last;
    }

    /**
     * @param line a line of the report
     * @return the line, ready to give its fields
     * @throws RuntimeIOException if the line has too few fields
     */
    public Fields split(final String line) {
        // starts[i] is where field i starts; starts[lastColumn + 1] is one past the end of field lastColumn
        final int[] starts = new int[lastColumn + 2];
        int tab = -1;
        for (int i = 0; i <= lastColumn; i++) {
            starts[i] = tab + 1;
            tab = line.indexOf(TAB, tab + 1);
            if (tab < 0 && i < lastColumn) {
                throw new RuntimeIOException("Too few columns in line: " + line);
            }
        }
        starts[lastColumn + 1] = tab < 0 ? line.length() + 1 : tab + 1;
        return new Fields(line, starts);
    }

    /** The fields of one line. */
    public final class Fields {
        private final String line;
        private final int[] starts;

        private Fields(final String line, final int[] starts) {
            this.line = line;
            this.starts = starts;
        }

        /** @return the field of the column named at this index in the constructor's list of column names */
        public String get(final int index) {
            final int column = columns[index];
            // A field ends at the tab before the start of the next one, or at the end of the line
            return line.substring(starts[column], starts[column + 1] - 1);
        }
    }
}
