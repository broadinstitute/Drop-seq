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
import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;
import java.util.NoSuchElementException;
import java.util.Random;

public class RunMergingIteratorTest {
    /** An item that is ordered by its key only, so that the order of equal items shows which input they came from. */
    private static class Item {
        private final int key;
        private final String label;

        private Item(final int key, final String label) {
            this.key = key;
            this.label = label;
        }
    }

    private static final Comparator<Item> BY_KEY = Comparator.comparingInt((Item item) -> item.key);

    private static List<String> merge(final List<List<Item>> inputs) {
        final List<PeekingIterator<Item>> iterators = new ArrayList<>();
        for (final List<Item> input : inputs) {
            iterators.add(Iterators.peekingIterator(input.iterator()));
        }
        final RunMergingIterator<Item> merged = new RunMergingIterator<>(iterators, BY_KEY);
        final List<String> result = new ArrayList<>();
        while (merged.hasNext()) {
            result.add(merged.next().label);
        }
        return result;
    }

    /**
     * The merge of sorted inputs without any merging code: all the items in the order of the inputs, stably sorted by
     * key, so items with equal keys stay in input order.
     */
    private static List<String> expected(final List<List<Item>> inputs) {
        final List<Item> all = new ArrayList<>();
        inputs.forEach(all::addAll);
        all.sort(BY_KEY);
        final List<String> result = new ArrayList<>();
        all.forEach(item -> result.add(item.label));
        return result;
    }

    /**
     * Random inputs with few distinct keys, so that keys are shared between inputs, runs of equal keys within an
     * input are common, and some inputs are empty.  Keys that are not shared, in long runs, are covered by testDisjointKeys.
     */
    @Test
    public void testRandomInputsWithSharedKeys() {
        final Random random = new Random(7);
        for (int trial = 0; trial < 200; trial++) {
            final List<List<Item>> inputs = new ArrayList<>();
            final int numInputs = random.nextInt(6);
            for (int i = 0; i < numInputs; i++) {
                final List<Item> input = new ArrayList<>();
                final int size = random.nextInt(30);
                for (int j = 0; j < size; j++) {
                    input.add(new Item(random.nextInt(12), "i" + i + "." + j));
                }
                input.sort(BY_KEY);
                inputs.add(input);
            }
            Assert.assertEquals(merge(inputs), expected(inputs), "trial " + trial);
        }
    }

    /** Inputs that do not share keys, so each input is delivered in long runs. */
    @Test
    public void testDisjointKeys() {
        final List<List<Item>> inputs = new ArrayList<>();
        for (int i = 0; i < 3; i++) {
            final List<Item> input = new ArrayList<>();
            for (int key = i; key < 300; key += 3) {
                for (int j = 0; j < 4; j++) {
                    input.add(new Item(key, "i" + i + ".k" + key + "." + j));
                }
            }
            inputs.add(input);
        }
        Assert.assertEquals(merge(inputs), expected(inputs));
    }

    @Test
    public void testNoInputsAndExhaustion() {
        final RunMergingIterator<Item> none = new RunMergingIterator<>(Collections.emptyList(), BY_KEY);
        Assert.assertFalse(none.hasNext());
        Assert.assertThrows(NoSuchElementException.class, none::next);
    }

    /** An iterator that records that it was closed. */
    private static class ClosableIterator implements PeekingIterator<Item>, java.io.Closeable {
        private final PeekingIterator<Item> inner = Iterators.peekingIterator(Collections.singletonList(new Item(1, "a")).iterator());
        private boolean closed;

        @Override public boolean hasNext() { return inner.hasNext(); }
        @Override public Item peek() { return inner.peek(); }
        @Override public Item next() { return inner.next(); }
        @Override public void remove() { inner.remove(); }
        @Override public void close() { closed = true; }
    }

    @Test
    public void testCloseClosesTheInputs() {
        final List<ClosableIterator> inputs = java.util.Arrays.asList(new ClosableIterator(), new ClosableIterator());
        new RunMergingIterator<>(inputs, BY_KEY).close();
        Assert.assertTrue(inputs.get(0).closed && inputs.get(1).closed);
    }
}
