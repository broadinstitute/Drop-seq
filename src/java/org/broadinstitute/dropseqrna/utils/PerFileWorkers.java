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

import htsjdk.samtools.util.Log;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.function.BiConsumer;
import java.util.function.Supplier;

/**
 * Process a list of input files on several threads, one whole file per task, with state that belongs to a thread and is
 * handed back at the end.  For order-independent work that sums over files (counting, histograms): each thread reads its
 * files with an ordinary single-threaded reader and updates its own state, so no record is handed from one thread to
 * another, and the caller merges the states.
 * <p>
 * Files are taken from a shared queue in list order, so with fewer threads than files, a thread that finishes early
 * takes the next file.  The number of threads is capped by the number of files.
 */
public class PerFileWorkers {

    private PerFileWorkers() {}

    /**
     * Decide between per-file workers and a pooled reader for {@code numFiles} inputs and {@code requestedThreads}.
     * <ul>
     * <li>At least 3 files per thread: the pool (per-file workers gain little once each thread has several files).</li>
     * <li>A single file: the pool (per-file workers cannot split one file).</li>
     * <li>Otherwise per-file workers with {@code ceil(files / ceil(files / threads))} threads, the fewest that finish in the
     * same number of rounds, so no thread sits idle in a round.  But if that is less than half the requested threads, the
     * pool, which can use them all.</li>
     * </ul>
     * @return the number of per-file threads to use, or 0 to use the pool
     */
    public static int perFileThreadsOrPool(final int numFiles, final int requestedThreads) {
        if (numFiles <= 1 || numFiles >= 3 * requestedThreads) {
            return 0;
        }
        final int rounds = (numFiles + requestedThreads - 1) / requestedThreads;
        final int perFile = (numFiles + rounds - 1) / rounds;
        return 2 * perFile < requestedThreads ? 0 : perFile;
    }

    /** The number of threads {@link #run} starts: the request, capped by the number of files, at least 1. */
    public static int threadsToUse(final int numFiles, final int requestedThreads) {
        return Math.max(1, Math.min(requestedThreads, numFiles));
    }

    /**
     * Log how many threads {@link #run} will use for these files, and warn if the request does not fit: more threads
     * than files (the extra ones are not started), or a count that does not divide the files, which leaves threads idle in
     * the last round when the files are of similar size.
     */
    public static void logThreadAssignment(final Log log, final int numFiles, final int requestedThreads) {
        final int used = threadsToUse(numFiles, requestedThreads);
        log.info(String.format("Reading each of the %d input(s) whole on its own thread, using %d thread(s).", numFiles, used));
        if (requestedThreads > numFiles) {
            log.warn(String.format("%d threads requested but there are only %d input(s); the extra %d thread(s) are not used.",
                    requestedThreads, numFiles, requestedThreads - numFiles));
        } else if (numFiles % used != 0) {
            final int rounds = (numFiles + used - 1) / used;
            final int sameSpeed = (numFiles + rounds - 1) / rounds;
            log.warn(String.format("%d inputs on %d threads leaves some threads idle in the last round; with inputs of similar size, " +
                    "%d threads would take as long.", numFiles, used, sameSpeed));
        }
    }

    /**
     * @param files the files to process
     * @param numThreads the most threads to use, at least 1
     * @param newState makes the state of one thread; called once per thread, on that thread
     * @param task processes one file, updating the state of the thread that runs it
     * @return the state of each thread that was started, in no particular order.  If a task fails, the other threads
     * stop taking files and the first failure is rethrown here.
     */
    public static <S> List<S> run(final List<Path> files, final int numThreads, final Supplier<S> newState,
                                  final BiConsumer<Path, S> task) {
        final int threads = threadsToUse(files.size(), numThreads);
        final ConcurrentLinkedQueue<Path> queue = new ConcurrentLinkedQueue<>(files);
        final ExecutorService executor = Executors.newFixedThreadPool(threads, r -> {
            final Thread t = new Thread(r, "PerFileWorker");
            t.setDaemon(true);
            return t;
        });
        final List<Future<S>> futures = new ArrayList<>(threads);
        for (int i = 0; i < threads; i++) {
            futures.add(executor.submit(() -> {
                final S state = newState.get();
                for (Path file = queue.poll(); file != null; file = queue.poll()) {
                    try {
                        task.accept(file, state);
                    } catch (RuntimeException e) {
                        queue.clear();
                        throw e;
                    }
                }
                return state;
            }));
        }
        executor.shutdown();
        final List<S> states = new ArrayList<>(threads);
        RuntimeException failure = null;
        for (final Future<S> future : futures) {
            try {
                states.add(future.get());
            } catch (InterruptedException e) {
                throw new RuntimeException(e);
            } catch (ExecutionException e) {
                if (failure == null) {
                    failure = e.getCause() instanceof RuntimeException re ? re : new RuntimeException(e.getCause());
                }
            }
        }
        if (failure != null) {
            throw failure;
        }
        return states;
    }
}
