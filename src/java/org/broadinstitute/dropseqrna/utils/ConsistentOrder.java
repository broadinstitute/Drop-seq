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
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;

/**
 * Combines several lists that each give the order of some of the same items, such as the contigs found in each of
 * several sorted files, which may lack some contigs, into one order that every list follows.
 */
public final class ConsistentOrder {
    private ConsistentOrder() {
    }

    /**
     * @param orders each list is a sequence in which its items must come, and has no repeated items.  Items are compared
     *               with equals.
     * @return every item of every list, once, in an order that follows each list.  Where the lists do not decide
     * between two items, the item that was first met, going through the lists in order, comes first.
     * @throws IllegalArgumentException if the lists disagree, so that no order follows all of them
     */
    public static <T> List<T> merge(final List<? extends List<T>> orders) {
        // The position at which each item was first met, and the items that must follow each item
        final Map<T, Integer> firstMet = new LinkedHashMap<>();
        final List<T> items = new ArrayList<>();
        for (final List<T> order : orders) {
            for (final T item : order) {
                if (firstMet.putIfAbsent(item, items.size()) == null) {
                    items.add(item);
                }
            }
        }
        final List<List<Integer>> followers = new ArrayList<>(items.size());
        final int[] numPredecessors = new int[items.size()];
        for (int i = 0; i < items.size(); i++) {
            followers.add(new ArrayList<>());
        }
        // Following only the neighbours in each list is enough: the order is transitive.  A repeated pair is
        // counted twice and released twice, so the counts balance.
        for (final List<T> order : orders) {
            for (int i = 1; i < order.size(); i++) {
                final int before = firstMet.get(order.get(i - 1));
                final int after = firstMet.get(order.get(i));
                followers.get(before).add(after);
                numPredecessors[after]++;
            }
        }
        final PriorityQueue<Integer> ready = new PriorityQueue<>();
        for (int i = 0; i < items.size(); i++) {
            if (numPredecessors[i] == 0) {
                ready.add(i);
            }
        }
        final List<T> result = new ArrayList<>(items.size());
        while (!ready.isEmpty()) {
            final int next = ready.poll();
            result.add(items.get(next));
            for (final int follower : followers.get(next)) {
                if (--numPredecessors[follower] == 0) {
                    ready.add(follower);
                }
            }
        }
        if (result.size() < items.size()) {
            final List<T> unordered = new ArrayList<>();
            for (int i = 0; i < items.size(); i++) {
                if (numPredecessors[i] > 0) {
                    unordered.add(items.get(i));
                }
            }
            throw new IllegalArgumentException("The orders disagree about the order of " + unordered);
        }
        return result;
    }
}
