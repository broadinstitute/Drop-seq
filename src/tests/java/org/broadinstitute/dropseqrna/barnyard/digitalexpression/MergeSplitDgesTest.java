/*
 * MIT License
 *
 * Copyright 2024 Broad Institute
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
package org.broadinstitute.dropseqrna.barnyard.digitalexpression;

import org.broadinstitute.dropseqrna.utils.TestUtils;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import htsjdk.samtools.util.IOUtil;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.Map;
import java.util.Random;
import java.util.Set;
import java.util.TreeMap;
import java.util.List;
import java.util.function.IntPredicate;

public class MergeSplitDgesTest {
 private static final File TEST_DATA_DIR = new File("testdata/org/broadinstitute/dropseq/barnyard/digitalexpression/tools");
 private static final File INPUT1 = new File(TEST_DATA_DIR, "MergeSplitDge.1.digital_expression.txt.gz");
 private static final File INPUT2 = new File(TEST_DATA_DIR, "MergeSplitDge.2.digital_expression.txt.gz");
 private static final List<File> INPUTS = Arrays.asList(INPUT1, INPUT2);
 private static final File EXPECTED_OUTPUT = new File(TEST_DATA_DIR, "MergeSplitDge.expected.digital_expression.txt.gz");
 private static final File EXPECTED_PREFIX_OUTPUT = new File(TEST_DATA_DIR, "MergeSplitDge.prefix.expected.digital_expression.txt.gz");


 @Test
 public void testBasic() {
  final MergeSplitDges clp = new MergeSplitDges();
  clp.INPUT = INPUTS;
  clp.OUTPUT = TestUtils.getTempReportFile("MergeDge", ".txt.gz");
  Assert.assertEquals(clp.doWork(), 0);
  Assert.assertTrue(TestUtils.dgeMatricesAreEqual(clp.OUTPUT, EXPECTED_OUTPUT));
 }

 @Test(expectedExceptions = IllegalArgumentException.class)
 public void testBarcodeCollision() {
  final MergeSplitDges clp = new MergeSplitDges();
  clp.INPUT = Arrays.asList(INPUT1, INPUT1);
  clp.OUTPUT = TestUtils.getTempReportFile("MergeDge", ".txt.gz");
  clp.doWork();
 }

 @Test
 void testPrefix() {
  final MergeSplitDges clp = new MergeSplitDges();
  clp.INPUT = Arrays.asList(INPUT1, INPUT1);
  clp.PREFIX = Arrays.asList("1_", "2_");
  clp.OUTPUT = TestUtils.getTempReportFile("MergeDge", ".txt.gz");
  Assert.assertEquals(clp.doWork(), 0);
  Assert.assertTrue(TestUtils.dgeMatricesAreEqual(clp.OUTPUT, EXPECTED_PREFIX_OUTPUT));
 }

 @Test
 public void testEmptyPrefix() {
  final MergeSplitDges clp = new MergeSplitDges();
  clp.INPUT = INPUTS;
  clp.PREFIX = Collections.emptyList();
  clp.OUTPUT = TestUtils.getTempReportFile("MergeDge", ".txt.gz");
  Assert.assertEquals(clp.doWork(), 0);
  Assert.assertTrue(TestUtils.dgeMatricesAreEqual(clp.OUTPUT, EXPECTED_OUTPUT));
 }

 @Test(expectedExceptions = IllegalArgumentException.class)
 void testOutOfOrderGenes() {
  final MergeSplitDges clp = new MergeSplitDges();
  clp.INPUT = List.of(new File(TEST_DATA_DIR, "MergeSplitDge.wrongOrder.digital_expression.txt.gz"));
  clp.OUTPUT = TestUtils.getTempReportFile("MergeDge", ".txt.gz");
  clp.doWork();

 }
 /**
  * The merged output must not depend on which input a cell is in, or on the order of the inputs.
  * The same cells are divided into two slices in two different ways, and each way is merged in both input orders.
  */
 @Test
 public void testOutputIndependentOfSliceAssignmentAndInputOrder() throws IOException {
  final List<String[]> merged = readDenseRows(EXPECTED_OUTPUT);
  final List<List<String>> outputs = new ArrayList<>();
  final IntPredicate[] assignments = {c -> c % 2 == 0, c -> c % 3 == 0};
  for (final IntPredicate toFirstSlice : assignments) {
   final File first = writeColumns(merged, toFirstSlice);
   final File second = writeColumns(merged, c -> !toFirstSlice.test(c));
   outputs.add(mergeAndReadRows(Arrays.asList(first, second)));
   outputs.add(mergeAndReadRows(Arrays.asList(second, first)));
  }
  // Also the original two-slice split of the same cells.
  outputs.add(mergeAndReadRows(INPUTS));
  outputs.add(mergeAndReadRows(Arrays.asList(INPUT2, INPUT1)));
  for (int i = 1; i < outputs.size(); i++) {
   Assert.assertEquals(outputs.get(i), outputs.get(0), "output " + i);
  }
  final String[] barcodes = outputs.get(0).get(0).split("\t");
  final String[] sorted = barcodes.clone();
  Arrays.sort(sorted, 1, sorted.length);
  Assert.assertEquals(barcodes, sorted);
 }

 /**
  * Three generated inputs whose genes differ (so missing values are filled), with unshared random cell barcodes, whose
  * output is several BGZF blocks.  The expected rows are computed here, without the merging code: cells in barcode
  * order and genes in alphabetic order.  The output must be the same at any number of compression threads.
  */
 @DataProvider(name = "numThreads")
 public Object[][] numThreads() {
  return new Object[][]{{1}, {4}};
 }

 @Test(dataProvider = "numThreads")
 public void testLargeOutputAtAnyNumberOfThreads(final int numThreads) throws IOException {
  final Random random = new Random(1);
  final Set<String> usedBarcodes = new HashSet<>();
  final List<File> inputs = new ArrayList<>();
  // barcode -> gene -> value
  final Map<String, Map<String, String>> expected = new TreeMap<>();
  final int numGenes = 60;
  for (int i = 0; i < 3; i++) {
   final List<String> barcodes = new ArrayList<>();
   while (barcodes.size() < 4000) {
    final StringBuilder barcode = new StringBuilder();
    for (int b = 0; b < 16; b++) {
     barcode.append("ACGT".charAt(random.nextInt(4)));
    }
    if (usedBarcodes.add(barcode.toString())) {
     barcodes.add(barcode.toString());
    }
   }
   final File input = TestUtils.getTempReportFile("MergeDgeLarge", ".txt.gz");
   try (PrintWriter w = new PrintWriter(IOUtil.openFileForWriting(input))) {
    w.println("GENE\t" + String.join("\t", barcodes));
    for (int g = 0; g < numGenes; g++) {
     // Each input lacks every fourth gene, a different quarter for each input
     if ((g + i) % 4 == 0) {
      continue;
     }
     final String gene = String.format("GENE%03d", g);
     final List<String> values = new ArrayList<>();
     for (final String barcode : barcodes) {
      final String value = Integer.toString(random.nextInt(100));
      values.add(value);
      expected.computeIfAbsent(barcode, k -> new TreeMap<>()).put(gene, value);
     }
     w.println(gene + "\t" + String.join("\t", values));
    }
   }
   inputs.add(input);
  }
  final List<String> expectedRows = new ArrayList<>();
  expectedRows.add("GENE\t" + String.join("\t", expected.keySet()));
  for (int g = 0; g < numGenes; g++) {
   final String gene = String.format("GENE%03d", g);
   final List<String> row = new ArrayList<>();
   row.add(gene);
   for (final Map<String, String> byGene : expected.values()) {
    row.add(byGene.getOrDefault(gene, "0"));
   }
   expectedRows.add(String.join("\t", row));
  }
  final MergeSplitDges clp = new MergeSplitDges();
  clp.INPUT = inputs;
  clp.OUTPUT = TestUtils.getTempReportFile("MergeDgeLarge.merged", ".txt.gz");
  clp.NUM_THREADS = numThreads;
  Assert.assertNull(clp.customCommandLineValidation());
  Assert.assertEquals(clp.doWork(), 0);
  // More than one 64 KiB BGZF block, and more than the 1 MiB the output buffers
  Assert.assertTrue(expectedRows.stream().mapToInt(String::length).sum() > 1_000_000);
  final List<String> rows = new ArrayList<>();
  for (final String[] r : readDenseRows(clp.OUTPUT)) {
   rows.add(String.join("\t", r));
  }
  Assert.assertEquals(rows, expectedRows);
 }

 @Test
 public void testNumThreadsMustBePositive() {
  final MergeSplitDges clp = new MergeSplitDges();
  Assert.assertNull(clp.customCommandLineValidation());
  clp.NUM_THREADS = 0;
  Assert.assertNotNull(clp.customCommandLineValidation());
 }

 private List<String> mergeAndReadRows(final List<File> inputs) throws IOException {
  final MergeSplitDges clp = new MergeSplitDges();
  clp.INPUT = inputs;
  clp.OUTPUT = TestUtils.getTempReportFile("MergeDge", ".txt.gz");
  Assert.assertEquals(clp.doWork(), 0);
  final List<String> rows = new ArrayList<>();
  for (final String[] r : readDenseRows(clp.OUTPUT)) {
   rows.add(String.join("\t", r));
  }
  return rows;
 }

 /** Rows of a dense DGE, header row (GENE + barcodes) first, comment lines skipped. */
 private static List<String[]> readDenseRows(final File dge) throws IOException {
  final List<String[]> rows = new ArrayList<>();
  try (BufferedReader reader = IOUtil.openFileForBufferedReading(dge)) {
   String line;
   while ((line = reader.readLine()) != null) {
    if (!line.startsWith("#")) {
     rows.add(line.split("\t", -1));
    }
   }
  }
  return rows;
 }

 /** Write a dense DGE holding only the cell columns (index 0 = first cell) selected by the predicate. */
 private static File writeColumns(final List<String[]> rows, final IntPredicate keepCell) throws IOException {
  final File out = TestUtils.getTempReportFile("MergeDgeSlice", ".txt.gz");
  try (PrintWriter w = new PrintWriter(IOUtil.openFileForWriting(out))) {
   for (final String[] row : rows) {
    final List<String> kept = new ArrayList<>();
    kept.add(row[0]);
    for (int c = 0; c < row.length - 1; c++) {
     if (keepCell.test(c)) {
      kept.add(row[c + 1]);
     }
    }
    w.println(String.join("\t", kept));
   }
  }
  return out;
 }
}
