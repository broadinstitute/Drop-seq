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

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.function.Consumer;

import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

public class RoundRobinBatchExecutorTest {

    @DataProvider(name = "workerCounts")
    public Object[][] workerCounts() {
        return new Object[][]{{1}, {2}, {3}, {4}};
    }

    @Test(dataProvider = "workerCounts")
    public void testBatchesGoToWorkersRoundRobinInOrder(final int numWorkers) {
        final List<List<Integer>> seen = new ArrayList<>();
        final List<Consumer<Integer>> workers = new ArrayList<>();
        for (int i = 0; i < numWorkers; i++) {
            final List<Integer> mine = Collections.synchronizedList(new ArrayList<>());
            seen.add(mine);
            workers.add(mine::add);
        }
        // many more batches than the queues hold, and not a multiple of the number of workers
        final int numBatches = 103;
        try (RoundRobinBatchExecutor<Integer> executor = new RoundRobinBatchExecutor<>(workers, "test")) {
            for (int b = 0; b < numBatches; b++)
                executor.submit(b);
        }
        for (int w = 0; w < numWorkers; w++) {
            final List<Integer> expected = new ArrayList<>();
            for (int b = w; b < numBatches; b += numWorkers)
                expected.add(b);
            Assert.assertEquals(seen.get(w), expected);
        }
    }

    @Test
    public void testWorkerFailureIsRethrownByClose() {
        final List<Consumer<Integer>> workers = new ArrayList<>();
        for (int i = 0; i < 3; i++) {
            workers.add(b -> {
                if (b == 7)
                    throw new IllegalStateException("boom");
            });
        }
        final RoundRobinBatchExecutor<Integer> executor = new RoundRobinBatchExecutor<>(workers, "test");
        boolean failed = false;
        try {
            // more batches than the queues hold: the producer must not block on the failed worker
            for (int b = 0; b < 200; b++)
                executor.submit(b);
            executor.close();
        } catch (final RuntimeException e) {
            failed = true;
            Assert.assertTrue(e.getMessage().contains("boom"));
        }
        Assert.assertTrue(failed);
    }

    @Test
    public void testSingleWorkerRunsOnCallingThread() {
        final List<Thread> threads = new ArrayList<>();
        try (RoundRobinBatchExecutor<Integer> executor = new RoundRobinBatchExecutor<>(
                List.<Consumer<Integer>>of(b -> threads.add(Thread.currentThread())), "test")) {
            executor.submit(1);
            Assert.assertEquals(threads, List.of(Thread.currentThread()));
        }
    }
}
