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

import java.io.Closeable;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executor;
import java.util.concurrent.Executors;

/**
 * The threads that read and convert the inputs of a tool, as an {@link Executor} to give to
 * {@link ReadAheadTextFile} or {@link BatchedReadAheadIterator}.  The threads are daemon threads, so a tool that
 * fails does not hang waiting for them.  With no threads, a task runs on the thread that submits it, so the
 * reading is done by the consumer.
 */
public class ReaderThreads implements Executor, Closeable {
    private final ExecutorService pool;

    /**
     * @param numThreads number of threads, at least 0.  0 runs tasks on the calling thread.
     * @param threadNamePrefix name of the threads, to tell them apart in a profile or thread dump
     */
    public ReaderThreads(final int numThreads, final String threadNamePrefix) {
        if (numThreads < 0) {
            throw new IllegalArgumentException("numThreads must be >= 0, not " + numThreads);
        }
        pool = numThreads == 0 ? null : Executors.newFixedThreadPool(numThreads, r -> {
            final Thread thread = new Thread(r, threadNamePrefix);
            thread.setDaemon(true);
            return thread;
        });
    }

    @Override
    public void execute(final Runnable task) {
        if (pool == null) {
            task.run();
        } else {
            pool.execute(task);
        }
    }

    /** Stops the threads, abandoning any reading that is still queued. */
    @Override
    public void close() {
        if (pool != null) {
            pool.shutdownNow();
        }
    }
}
