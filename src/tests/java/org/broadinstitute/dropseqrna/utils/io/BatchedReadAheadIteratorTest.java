/*
 * MIT License
 *
 * Copyright 2023 Broad Institute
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

import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.concurrent.CompletionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

public class BatchedReadAheadIteratorTest {

    private static List<Integer> drain(final BatchedReadAheadIterator<Integer, Integer> it) {
        final List<Integer> ret = new ArrayList<>();
        while (it.hasNext()) {
            ret.add(it.next());
        }
        return ret;
    }

    // Several batches, a final partial batch, and a source with an exact multiple of the batch size
    @Test
    public void testOrderWithPoolAndInline() {
        final ExecutorService pool = Executors.newFixedThreadPool(2);
        try {
            for (final int n : new int[] {0, 1, 7, 10, 11, 1000}) {
                final List<Integer> expected = IntStream.range(0, n).map(i -> i * 2).boxed().collect(Collectors.toList());
                final List<Integer> source = IntStream.range(0, n).boxed().collect(Collectors.toList());
                Assert.assertEquals(drain(new BatchedReadAheadIterator<>(source.iterator(), i -> i * 2, pool, 5, 3)), expected);
                Assert.assertEquals(drain(new BatchedReadAheadIterator<>(source.iterator(), i -> i * 2, Runnable::run, 5, 3)), expected);
            }
        } finally {
            pool.shutdownNow();
        }
    }

    // A failure while mapping is thrown to the consumer, after items that precede the failed batch
    @Test
    public void testFailureIsRethrown() {
        final ExecutorService pool = Executors.newFixedThreadPool(2);
        try {
            final List<Integer> source = IntStream.range(0, 100).boxed().collect(Collectors.toList());
            final BatchedReadAheadIterator<Integer, Integer> it = new BatchedReadAheadIterator<>(source.iterator(), i -> {
                if (i == 42) {
                    throw new IllegalStateException("boom");
                }
                return i;
            }, pool, 10, 4);
            final List<Integer> read = new ArrayList<>();
            try {
                while (it.hasNext()) {
                    read.add(it.next());
                }
                Assert.fail("Expected a failure");
            } catch (CompletionException e) {
                Assert.assertTrue(e.getCause() instanceof IllegalStateException);
            }
            // The iterator looks one item ahead, so the failure can surface while taking the last item before the failed batch
            Assert.assertTrue(read.size() >= 39 && read.size() <= 40, "Read " + read.size());
            Assert.assertEquals(read, IntStream.range(0, read.size()).boxed().collect(Collectors.toList()));
        } finally {
            pool.shutdownNow();
        }
    }

    @Test(expectedExceptions = IllegalArgumentException.class)
    public void testInvalidBatchSize() {
        new BatchedReadAheadIterator<>(Collections.<Integer>emptyIterator(), i -> i, Runnable::run, 0, 1);
    }
}
