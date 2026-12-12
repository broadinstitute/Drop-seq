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

import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.RuntimeIOException;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.CompletionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;

public class ReadAheadTextFileTest {

    private static File writeFile(final String suffix, final int numDataLines) throws IOException {
        final File file = File.createTempFile("ReadAheadTextFileTest", suffix);
        file.deleteOnExit();
        try (PrintWriter writer = new PrintWriter(IOUtil.openFileForWriting(file))) {
            writer.println("HEADER\tCOL");
            for (int i = 0; i < numDataLines; i++) {
                writer.println("row" + i + "\tx");
                if (i % 50 == 0) {
                    // Empty lines are not data
                    writer.println();
                }
            }
        }
        return file;
    }

    private static List<String> drain(final ReadAheadTextFile<String> file) {
        final List<String> ret = new ArrayList<>();
        while (file.hasNext()) {
            ret.add(file.next());
        }
        return ret;
    }

    /** The header, then the converted data lines in file order, from a gzip file with a pool, and plain with none. */
    @Test
    public void testHeaderAndLinesInOrder() throws IOException {
        final int n = 5000;
        final List<String> expected = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            expected.add("ROW" + i);
        }
        final ExecutorService pool = Executors.newFixedThreadPool(3);
        try {
            for (final String suffix : new String[] {".txt", ".txt.gz"}) {
                final File file = writeFile(suffix, n);
                // A batch size that does not divide the number of lines
                try (ReadAheadTextFile<String> pooled = new ReadAheadTextFile<>(file, header -> line -> line.substring(0, line.indexOf('\t')).toUpperCase(), pool, 7, 3);
                     ReadAheadTextFile<String> inline = new ReadAheadTextFile<>(file, header -> line -> line.substring(0, line.indexOf('\t')).toUpperCase(), Runnable::run)) {
                    Assert.assertEquals(pooled.getHeader(), "HEADER\tCOL");
                    Assert.assertEquals(pooled.peek(), "ROW0");
                    Assert.assertEquals(drain(pooled), expected);
                    Assert.assertEquals(inline.getHeader(), "HEADER\tCOL");
                    Assert.assertEquals(drain(inline), expected);
                }
            }
        } finally {
            pool.shutdownNow();
        }
    }

    /** The converter is made from the header, before any line is converted, and may reject the file. */
    @Test
    public void testConverterIsMadeFromHeader() throws IOException {
        final File file = writeFile(".txt", 100);
        final ExecutorService pool = Executors.newFixedThreadPool(2);
        try (ReadAheadTextFile<String> lines = new ReadAheadTextFile<String>(file, header -> {
            final String suffix = header.substring(header.indexOf('\t') + 1);
            return line -> line.substring(0, line.indexOf('\t')) + "/" + suffix;
        }, pool, 5, 4)) {
            final List<String> result = drain(lines);
            Assert.assertEquals(result.size(), 100);
            Assert.assertEquals(result.get(0), "row0/COL");
            Assert.assertEquals(result.get(99), "row99/COL");
        } finally {
            pool.shutdownNow();
        }
        Assert.assertThrows(IllegalArgumentException.class, () -> new ReadAheadTextFile<String>(file, header -> {
            throw new IllegalArgumentException("bad header");
        }, Runnable::run));
    }

    @Test
    public void testHeaderOnlyFileHasNoLines() throws IOException {
        try (ReadAheadTextFile<String> file = new ReadAheadTextFile<>(writeFile(".txt", 0), header -> line -> line, Runnable::run)) {
            Assert.assertEquals(file.getHeader(), "HEADER\tCOL");
            Assert.assertFalse(file.hasNext());
        }
    }

    @Test(expectedExceptions = RuntimeIOException.class)
    public void testEmptyFileHasNoHeader() throws IOException {
        final File empty = File.createTempFile("ReadAheadTextFileTest", ".txt");
        empty.deleteOnExit();
        new ReadAheadTextFile<String>(empty, header -> line -> line, Runnable::run);
    }

    /** A failure in the line converter, which runs on the pool, reaches the consumer. */
    @Test(expectedExceptions = CompletionException.class)
    public void testConverterFailureReachesConsumer() throws IOException {
        final ExecutorService pool = Executors.newFixedThreadPool(2);
        try (ReadAheadTextFile<String> file = new ReadAheadTextFile<>(writeFile(".txt", 100), header -> line -> {
            if (line.startsWith("row60\t")) {
                throw new IllegalStateException("bad line");
            }
            return line;
        }, pool, 10, 2)) {
            drain(file);
        } finally {
            pool.shutdownNow();
        }
    }
}
