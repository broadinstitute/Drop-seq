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

import org.testng.Assert;
import org.testng.annotations.Test;

import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;

public class PerFileWorkersTest {

    @Test
    public void testEveryFileProcessedOnceAndStatesSum() {
        final List<Path> files = new ArrayList<>();
        for (int i = 0; i < 10; i++) {
            files.add(Paths.get("f" + i));
        }
        final AtomicInteger created = new AtomicInteger();
        final List<List<String>> states = PerFileWorkers.run(files, 3,
                () -> {
                    created.incrementAndGet();
                    return new ArrayList<String>();
                },
                (file, state) -> state.add(file.toString()));
        Assert.assertEquals(states.size(), 3);
        Assert.assertEquals(created.get(), 3);
        final List<String> all = new ArrayList<>();
        states.forEach(all::addAll);
        Assert.assertEquals(all.size(), 10);
        Assert.assertEquals(all.stream().distinct().count(), 10);
    }

    @Test
    public void testThreadsCappedByFiles() {
        final List<Path> files = List.of(Paths.get("a"), Paths.get("b"));
        final List<AtomicInteger> states = PerFileWorkers.run(files, 8, AtomicInteger::new, (f, s) -> s.incrementAndGet());
        Assert.assertEquals(states.size(), 2);
    }

    @Test(expectedExceptions = IllegalStateException.class)
    public void testFailureIsRethrown() {
        final List<Path> files = List.of(Paths.get("a"), Paths.get("b"), Paths.get("c"));
        PerFileWorkers.run(files, 2, () -> 0, (f, s) -> {
            throw new IllegalStateException("boom");
        });
    }

    @Test
    public void testPerFileThreadsOrPool() {
        // {files, threads, expected per-file threads (0 = pool)}
        final int[][] cases = {
                {1, 1, 0}, {1, 8, 0},            // a single file cannot be split
                {8, 8, 8}, {8, 4, 4}, {8, 2, 0}, // one round, two rounds, 4 files per thread -> pool
                {8, 3, 3}, {8, 5, 4}, {8, 7, 4}, // 5..7 threads need 2 rounds, same as 4
                {9, 3, 0},                       // exactly 3 files per thread -> pool
                {8, 12, 8}, {2, 8, 0}, {3, 8, 0} // fewer than half the threads would be used -> pool
        };
        for (final int[] c : cases) {
            Assert.assertEquals(PerFileWorkers.perFileThreadsOrPool(c[0], c[1]), c[2], c[0] + " files, " + c[1] + " threads");
        }
        Assert.assertEquals(PerFileWorkers.threadsToUse(2, 8), 2);
    }
}
