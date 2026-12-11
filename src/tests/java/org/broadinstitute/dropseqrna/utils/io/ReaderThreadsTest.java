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

import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.concurrent.CompletableFuture;

public class ReaderThreadsTest {
    /** With no threads the task runs on the calling thread, before execute returns. */
    @Test
    public void testNoThreadsRunsOnCaller() {
        final ReaderThreads readers = new ReaderThreads(0, "test-reader");
        final Thread[] ran = new Thread[1];
        readers.execute(() -> ran[0] = Thread.currentThread());
        Assert.assertSame(ran[0], Thread.currentThread());
        readers.close();
    }

    /** With threads the task runs on a daemon thread with the given name. */
    @Test
    public void testThreadsAreNamedDaemons() throws Exception {
        final ReaderThreads readers = new ReaderThreads(2, "test-reader");
        final CompletableFuture<Thread> thread = new CompletableFuture<>();
        readers.execute(() -> thread.complete(Thread.currentThread()));
        final Thread ran = thread.get();
        Assert.assertNotSame(ran, Thread.currentThread());
        Assert.assertEquals(ran.getName(), "test-reader");
        Assert.assertTrue(ran.isDaemon());
        readers.close();
    }

    @Test(expectedExceptions = IllegalArgumentException.class)
    public void testNegativeThreads() {
        new ReaderThreads(-1, "test-reader");
    }
}
