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
import htsjdk.samtools.util.CloserUtil;

import java.io.Closeable;

import java.util.Comparator;
import java.util.Iterator;
import java.util.List;
import java.util.NoSuchElementException;
import java.util.PriorityQueue;

/**
 * Merges sorted iterators into one sorted iterator, as htsjdk's MergingIterator does: when items of different
 * iterators are equal, the one from the iterator that comes first in the list is delivered first.  It differs in how
 * it orders the iterators.  It keeps delivering from one iterator for as long as that iterator's next item still comes
 * before every other iterator's next item, and only then uses its priority queue, so the queue is used once per run of
 * items and not once per item.  This is much cheaper when the runs are long, for example when the items are the lines of
 * reports sorted by cell and the cells of different inputs are different.  The order delivered is the same either way.
 * <p>
 * Each item is compared once with the next item of the iterator that would follow.  Use it with iterators that
 * read ahead, such as {@link ReadAheadTextFile}, so that reading the inputs is off the consumer's thread.
 *
 * @param <T> type of the items
 */
public class RunMergingIterator<T> implements Iterator<T>, Closeable {
    private final List<? extends PeekingIterator<T>> iterators;
    private final Comparator<? super T> comparator;
    // The iterators other than the current one that have items, in the order they would be delivered
    private final PriorityQueue<Source> queue;
    // The iterator being delivered from, or null when all are exhausted
    private Source current;

    /**
     * @param iterators each sorted by the comparator.  An iterator that is exhausted is ignored.
     * @param comparator the order of the items
     */
    public RunMergingIterator(final List<? extends PeekingIterator<T>> iterators, final Comparator<? super T> comparator) {
        this.iterators = iterators;
        this.comparator = comparator;
        queue = new PriorityQueue<>(Math.max(1, iterators.size()), this::compareHeads);
        for (int i = 0; i < iterators.size(); i++) {
            if (iterators.get(i).hasNext()) {
                queue.add(new Source(iterators.get(i), i));
            }
        }
        current = queue.poll();
    }

    @Override
    public boolean hasNext() {
        return current != null;
    }

    @Override
    public T next() {
        if (current == null) {
            throw new NoSuchElementException();
        }
        final T item = current.iterator.next();
        if (!current.iterator.hasNext()) {
            current = queue.poll();
        } else {
            final Source other = queue.peek();
            if (other != null && compareHeads(current, other) > 0) {
                queue.add(current);
                current = queue.poll();
            }
        }
        return item;
    }

    /** Closes the iterators that are {@link Closeable}, such as {@link ReadAheadTextFile}. */
    @Override
    public void close() {
        iterators.forEach(CloserUtil::close);
    }

    /** Order by the next item of each source, then by the position of the source in the list. */
    private int compareHeads(final Source a, final Source b) {
        final int cmp = comparator.compare(a.iterator.peek(), b.iterator.peek());
        return cmp != 0 ? cmp : Integer.compare(a.index, b.index);
    }

    private class Source {
        private final PeekingIterator<T> iterator;
        private final int index;

        private Source(final PeekingIterator<T> iterator, final int index) {
            this.iterator = iterator;
            this.index = index;
        }
    }
}
