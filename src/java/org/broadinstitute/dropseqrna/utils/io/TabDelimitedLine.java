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

/**
 * Looks at the fields of tab-delimited report lines and headers without splitting the whole line into an array of
 * Strings, for tools that pass most of each line through and only need a few fields, for example to merge sorted reports.
 */
public final class TabDelimitedLine {
    private static final char TAB = '\t';

    private TabDelimitedLine() {
    }

    /**
     * @param header the header line of a report
     * @param expectedFirstField what the first column of the report should be called
     * @param file the report, for the error message
     * @throws RuntimeIOException if the first field of the header is not expectedFirstField
     */
    public static void requireFirstField(final String header, final String expectedFirstField, final File file) {
        final int firstTab = header.indexOf(TAB);
        final String firstField = firstTab < 0 ? header : header.substring(0, firstTab);
        if (!firstField.equals(expectedFirstField)) {
            throw new RuntimeIOException("The first field in the header line of " + file.getAbsolutePath() +
                    " should be '" + expectedFirstField + "' but is '" + firstField + "'");
        }
    }

    /**
     * @param header the header line of a report
     * @param columnName a column of the report
     * @param file the report, for the error message
     * @return the index of the column, counting from 0
     * @throws RuntimeIOException if the header has no such column
     */
    public static int columnIndex(final String header, final String columnName, final File file) {
        final int column = Arrays.asList(header.split("\\t", -1)).indexOf(columnName);
        if (column < 0) {
            throw new RuntimeIOException("No " + columnName + " column in " + file.getAbsolutePath());
        }
        return column;
    }

    /**
     * @param line a line of a report
     * @param column the index of a column, counting from 0
     * @return the field in the column.  Only the line up to the end of that field is looked at.
     * @throws IllegalArgumentException if the line has too few fields
     */
    public static String field(final String line, final int column) {
        int start = 0;
        for (int i = 0; i < column; i++) {
            start = line.indexOf(TAB, start) + 1;
            if (start == 0) {
                throw new IllegalArgumentException("Too few columns for column " + column + " in line: " + line);
            }
        }
        final int end = line.indexOf(TAB, start);
        return end < 0 ? line.substring(start) : line.substring(start, end);
    }

    /**
     * Cheaper than calling {@link #field} for each of the first columns, which looks at the start of the line again each time.
     *
     * @param line a line of a report
     * @param count how many fields to return
     * @return the first count fields of the line.  Only the line up to the end of the last of them is looked at.
     * @throws IllegalArgumentException if the line has fewer than count fields
     */
    public static String[] leadingFields(final String line, final int count) {
        final String[] fields = new String[count];
        int start = 0;
        for (int i = 0; i < count; i++) {
            final int end = line.indexOf(TAB, start);
            if (end < 0 && i < count - 1) {
                throw new IllegalArgumentException("Too few columns for " + count + " fields in line: " + line);
            }
            fields[i] = end < 0 ? line.substring(start) : line.substring(start, end);
            start = end + 1;
        }
        return fields;
    }

    /** @return the number of tab-separated fields in the line */
    public static int countFields(final String line) {
        int fields = 1;
        for (int tab = line.indexOf(TAB); tab >= 0; tab = line.indexOf(TAB, tab + 1)) {
            fields++;
        }
        return fields;
    }
}
