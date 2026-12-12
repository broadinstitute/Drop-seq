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

import com.google.common.collect.PeekingIterator;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.NoSuchElementException;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.Executor;
import java.util.function.Function;

/**
 * Maps the items of a source iterator to another type on an {@link Executor}, in batches that run ahead of the
 * consumer.  Items are delivered in source order.
 * <p>
 * Each batch is mapped after the previous batch, so the source iterator is never used by two threads at once, and
 * no task waits for another, so the executor may have any number of threads.  A failure while reading or mapping is
 * rethrown, wrapped in a {@link java.util.concurrent.CompletionException}, from the consumer's call that needs the
 * failed batch.  With an executor that runs tasks on the calling thread ({@code Runnable::run}) this is a plain
 * mapping iterator that reads a few batches ahead.
 * <p>
 * The consumer methods are not thread safe.  The source is only read ahead, never closed.
 *
 * @param <S> type of the source items
 * @param <T> type of the items delivered
 */
public class BatchedReadAheadIterator<S, T> implements PeekingIterator<T> {
    private final Iterator<S> source;
    private final Function<S, T> mapper;
    private final Executor executor;
    private final int batchSize;
    private final ArrayDeque<CompletableFuture<List<T>>> readAhead = new ArrayDeque<>();
    private CompletableFuture<List<T>> lastRequested = CompletableFuture.completedFuture(null);
    private List<T> batch = new ArrayList<>();
    private int batchIndex = 0;
    private T next;

    /**
     * @param source the items to map.  Used from the executor's threads, one at a time, until it is exhausted.
     * @param mapper called on the executor's threads, for each item
     * @param executor where batches are mapped
     * @param batchSize number of items per task
     * @param batchesAhead number of batches that are mapped ahead of the consumer
     */
    public BatchedReadAheadIterator(final Iterator<S> source, final Function<S, T> mapper, final Executor executor,
                             final int batchSize, final int batchesAhead) {
        if (batchSize < 1 || batchesAhead < 1) {
            throw new IllegalArgumentException("batchSize and batchesAhead must be >= 1");
        }
        this.source = source;
        this.mapper = mapper;
        this.executor = executor;
        this.batchSize = batchSize;
        while (readAhead.size() < batchesAhead) {
            requestBatch();
        }
        advance();
    }

    @Override
    public boolean hasNext() {
        return next != null;
    }

    /** @return the item that {@link #next()} will return, without consuming it */
    @Override
    public T peek() {
        if (next == null) {
            throw new NoSuchElementException();
        }
        return next;
    }

    @Override
    public T next() {
        final T ret = peek();
        advance();
        return ret;
    }

    @Override
    public void remove() {
        throw new UnsupportedOperationException();
    }

    private void requestBatch() {
        lastRequested = lastRequested.thenApplyAsync(previous -> mapBatch(), executor);
        readAhead.add(lastRequested);
    }

    private List<T> mapBatch() {
        final List<T> ret = new ArrayList<>(batchSize);
        while (ret.size() < batchSize && source.hasNext()) {
            ret.add(mapper.apply(source.next()));
        }
        return ret;
    }

    private void advance() {
        while (batchIndex == batch.size() && !readAhead.isEmpty()) {
            batch = readAhead.poll().join();
            batchIndex = 0;
            if (batch.size() < batchSize) {
                // The source is exhausted: the batches still requested are empty
                readAhead.clear();
            } else {
                requestBatch();
            }
        }
        next = batchIndex < batch.size() ? batch.get(batchIndex++) : null;
    }
}
