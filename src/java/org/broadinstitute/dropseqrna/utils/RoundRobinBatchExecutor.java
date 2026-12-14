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

import java.util.List;
import java.util.concurrent.ArrayBlockingQueue;
import java.util.concurrent.BlockingQueue;
import java.util.concurrent.atomic.AtomicReference;
import java.util.function.Consumer;

/**
 * Hands batches of work from one producing thread to a fixed set of workers.  Batch number i goes to worker
 * i % (number of workers), so which worker sees which batch does not depend on timing.  A worker that
 * keeps state of its own (a partial result) therefore gets the same batches, in the same order, on every run.
 * <p>
 * Each worker has its own bounded queue, so the producer waits when its next worker is behind.  With a single
 * worker there are no threads: the batch is handled on the calling thread by {@link #submit}.
 * <p>
 * A failure in a worker is rethrown on the producing thread, from {@link #submit} or {@link #close}.  The other
 * workers keep taking batches off their queues, without handling them, so the producer never blocks on a dead
 * worker.
 * <p>
 * {@link #submit} and {@link #close} must be called from one thread.  {@link #close} waits for all submitted batches
 * to be handled; it may be called more than once.
 *
 * @param <B> the type of a batch
 */
public class RoundRobinBatchExecutor<B> implements AutoCloseable {
    private static final int QUEUE_BATCHES_PER_WORKER = 4;

    // Distinct instance so no real batch can be mistaken for it.
    private final Object endMarker = new Object();
    private final List<Consumer<B>> workers;
    private final List<BlockingQueue<Object>> queues;
    private final List<Thread> threads;
    private final AtomicReference<Throwable> failure = new AtomicReference<>();
    private int nextWorker = 0;
    private boolean closed = false;

    /**
     * @param workers one handler per worker.  Each is called by one thread only, for the batches given to it.
     * @param threadNamePrefix the workers' threads are named with this prefix and the worker number
     */
    public RoundRobinBatchExecutor(final List<Consumer<B>> workers, final String threadNamePrefix) {
        if (workers.isEmpty())
            throw new IllegalArgumentException("At least one worker is required.");
        this.workers = workers;
        if (workers.size() == 1) {
            this.queues = List.of();
            this.threads = List.of();
            return;
        }
        this.queues = new java.util.ArrayList<>();
        this.threads = new java.util.ArrayList<>();
        for (int i = 0; i < workers.size(); i++) {
            final BlockingQueue<Object> queue = new ArrayBlockingQueue<>(QUEUE_BATCHES_PER_WORKER);
            final Consumer<B> worker = workers.get(i);
            final Thread thread = new Thread(() -> drain(queue, worker), threadNamePrefix + "-" + i);
            thread.setDaemon(true);
            this.queues.add(queue);
            this.threads.add(thread);
            thread.start();
        }
    }

    /** Give the next batch to its worker, waiting if that worker's queue is full. */
    public void submit(final B batch) {
        if (this.closed)
            throw new IllegalStateException("Already closed.");
        rethrowFailure();
        if (this.workers.size() == 1) {
            this.workers.get(0).accept(batch);
            return;
        }
        put(this.queues.get(this.nextWorker), batch);
        this.nextWorker = (this.nextWorker + 1) % this.workers.size();
    }

    /** Wait until every submitted batch has been handled, and rethrow a worker's failure. */
    @Override
    public void close() {
        if (!this.closed) {
            this.closed = true;
            for (final BlockingQueue<Object> queue : this.queues)
                put(queue, this.endMarker);
            for (final Thread thread : this.threads)
                join(thread);
        }
        rethrowFailure();
    }

    private void drain(final BlockingQueue<Object> queue, final Consumer<B> worker) {
        while (true) {
            final Object item = take(queue);
            if (item == this.endMarker)
                return;
            if (this.failure.get() != null)
                continue;
            try {
                @SuppressWarnings("unchecked")
                final B batch = (B) item;
                worker.accept(batch);
            } catch (final Throwable t) {
                this.failure.compareAndSet(null, t);
            }
        }
    }

    private void rethrowFailure() {
        final Throwable t = this.failure.get();
        if (t != null)
            throw new RuntimeException("A batch worker failed: " + t, t);
    }

    private static Object take(final BlockingQueue<Object> queue) {
        try {
            return queue.take();
        } catch (final InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    private static void put(final BlockingQueue<Object> queue, final Object item) {
        try {
            queue.put(item);
        } catch (final InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    private static void join(final Thread thread) {
        try {
            thread.join();
        } catch (final InterruptedException e) {
            throw new RuntimeException(e);
        }
    }
}
