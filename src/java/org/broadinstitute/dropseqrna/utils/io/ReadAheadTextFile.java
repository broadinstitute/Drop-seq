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

import com.google.common.collect.Iterators;
import com.google.common.collect.PeekingIterator;
import htsjdk.samtools.util.CloserUtil;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.RuntimeIOException;

import java.io.BufferedReader;
import java.io.Closeable;
import java.io.File;
import java.util.Iterator;
import java.util.concurrent.Executor;
import java.util.function.Function;

/**
 * A text file, which may be gzipped, with a header line, whose data lines are read, and converted to another type,
 * ahead of the consumer on an {@link Executor}.  Use it to merge sorted files: the merge consumes one file at a
 * time, so reading each file ahead is what keeps the other files' readers busy, and the conversion (for example,
 * extracting the sort key from a line without parsing the rest of it) runs on the executor's threads rather than the
 * consumer's.  Data lines are delivered in file order.  Empty lines are skipped.
 * <p>
 * The header line is read when the file is opened.  The consumer methods are not thread safe.  With an executor that
 * runs tasks on the calling thread ({@code Runnable::run}) everything happens on the consumer's thread.
 * The thread count is the executor's: this class does not create threads.
 *
 * @param <T> the type a data line is converted to, never null
 */
public class ReadAheadTextFile<T> implements PeekingIterator<T>, Closeable {
    private static final int DEFAULT_BATCH_SIZE = 2000;
    private static final int DEFAULT_BATCHES_AHEAD = 8;

    private final BufferedReader reader;
    private final String header;
    private final BatchedReadAheadIterator<String, T> lines;

    /**
     * Opens the file, reading ahead in batches of 2000 lines, up to 8 batches ahead.
     *
     * @param converterForHeader called on the calling thread with the header line, before any data line is read, to
     *                           get the function that converts data lines, which is called on the executor's threads.
     *                           It may throw, to reject the header or the file.
     * @throws RuntimeIOException if the file has no header line
     */
    public ReadAheadTextFile(final File file, final Function<String, Function<String, T>> converterForHeader, final Executor executor) {
        this(file, converterForHeader, executor, DEFAULT_BATCH_SIZE, DEFAULT_BATCHES_AHEAD);
    }

    // Package private so tests can use small batches
    ReadAheadTextFile(final File file, final Function<String, Function<String, T>> converterForHeader, final Executor executor,
                      final int batchSize, final int batchesAhead) {
        reader = IOUtil.openFileForBufferedReading(file);
        // BufferedReader.lines() reports I/O errors as UncheckedIOException
        final Iterator<String> allLines = reader.lines().iterator();
        if (!allLines.hasNext()) {
            CloserUtil.close(reader);
            throw new RuntimeIOException("No header found in " + file.getAbsolutePath());
        }
        header = allLines.next();
        final Function<String, T> lineConverter;
        try {
            lineConverter = converterForHeader.apply(header);
        } catch (RuntimeException e) {
            CloserUtil.close(reader);
            throw e;
        }
        final Iterator<String> dataLines = Iterators.filter(allLines, line -> !line.isEmpty());
        lines = new BatchedReadAheadIterator<>(dataLines, lineConverter, executor, batchSize, batchesAhead);
    }

    /** @return the first line of the file */
    public String getHeader() {
        return header;
    }

    @Override
    public boolean hasNext() {
        return lines.hasNext();
    }

    /** @return the item that {@link #next()} will return, without consuming it */
    @Override
    public T peek() {
        return lines.peek();
    }

    @Override
    public T next() {
        return lines.next();
    }

    @Override
    public void remove() {
        lines.remove();
    }

    /** Closes the file.  Lines still being read ahead may fail. */
    @Override
    public void close() {
        CloserUtil.close(reader);
    }
}
