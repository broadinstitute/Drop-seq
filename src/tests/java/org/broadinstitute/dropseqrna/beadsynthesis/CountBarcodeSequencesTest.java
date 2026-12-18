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
package org.broadinstitute.dropseqrna.beadsynthesis;

import org.broadinstitute.dropseqrna.utils.TestUtils;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;
import java.io.FileNotFoundException;
import java.util.Arrays;
import java.util.Collections;

public class CountBarcodeSequencesTest {
 private static final File TEST_DATA_DIR = new File("testdata/org/broadinstitute/dropseq/beadsynthesis/CountBarcodeSequencesTest");
 private static final File PAIRED_BAM = new File(TEST_DATA_DIR, "unmapped_paired_reads.sam");
 private static final File ALLOW_LIST = new File(TEST_DATA_DIR, "allowList.txt");
 private static final File EXPECTED_NO_ALLOW_LIST = new File(TEST_DATA_DIR, "noAllowList.count_barcode_sequences_metrics");
 private static final File EXPECTED_ALLOW_LIST = new File(TEST_DATA_DIR, "allowList.count_barcode_sequences_metrics");
 private static final File EXPECTED_ALLOW_LIST_PSEUDOCOUNT = new File(TEST_DATA_DIR, "allowListPseudoCount.count_barcode_sequences_metrics");

 @Test(dataProvider = "testBasicDataProvider")
 public void testBasic(final String testName, final File allowList, final int allowListPseudoCount, final File expectedMetricsFile, final int numThreads)
         throws FileNotFoundException {
  final CountBarcodeSequences clp = new CountBarcodeSequences();
  clp.BARCODED_READ = 1;
  clp.OUTPUT = TestUtils.getTempReportFile(testName + ".", ".count_barcode_sequences_metrics");
  clp.INPUT = Collections.singletonList(PAIRED_BAM);
  clp.NUM_THREADS = numThreads;
  clp.BASE_RANGE = "1-4";
  clp.ALLOWED_BARCODES = allowList;
  clp.ALLOWLIST_PSEUDOCOUNT = allowListPseudoCount;
  Assert.assertEquals(clp.doWork(), 0);
  Assert.assertTrue(TestUtils.testMetricsFilesEqual(expectedMetricsFile, clp.OUTPUT));
 }

 @DataProvider(name = "testBasicDataProvider")
 public Object[][] testBasicDataProvider() {
  return new Object[][] {
          {"noAllowList", null, 0, EXPECTED_NO_ALLOW_LIST, 1},
          {"allowList", ALLOW_LIST, 0, EXPECTED_ALLOW_LIST, 1},
          {"allowListPseudoCount", ALLOW_LIST, 1, EXPECTED_ALLOW_LIST_PSEUDOCOUNT, 1},
          {"noAllowListThreads", null, 0, EXPECTED_NO_ALLOW_LIST, 4},
          {"allowListThreads", ALLOW_LIST, 0, EXPECTED_ALLOW_LIST, 4},
          {"allowListPseudoCountThreads", ALLOW_LIST, 1, EXPECTED_ALLOW_LIST_PSEUDOCOUNT, 4},
  };

 }

 @Test(dataProvider = "twoInputsDataProvider")
 public void testTwoInputsThreadCountsAgree(final File allowList) throws FileNotFoundException {
  // {NUM_THREADS, READER_THREADS, COUNTING_THREADS, PER_FILE_READERS (1 = on)}: the first is the single-threaded
  // reference.  NUM_THREADS is ignored when the other two are given, and the split is automatic when they are null.
  final Integer[][] threads = {{1, null, null, 0}, {2, null, null, 0}, {3, null, null, 0}, {4, null, null, 0}, {8, null, null, 0},
          {1, 2, 0, 0}, {1, 1, 1, 0}, {1, 3, 1, 0}, {1, 2, 4, 0}, {1, null, null, 1}, {2, null, null, 1}, {8, null, null, 1}};
  File reference = null;
  for (final Integer[] t : threads) {
   final CountBarcodeSequences clp = new CountBarcodeSequences();
   clp.BARCODED_READ = 1;
   clp.OUTPUT = TestUtils.getTempReportFile("twoInputs" + t[0] + "." + t[1] + "." + t[2] + "." + t[3] + ".", ".count_barcode_sequences_metrics");
   clp.INPUT = Arrays.asList(PAIRED_BAM, PAIRED_BAM);
   clp.NUM_THREADS = t[0];
   clp.READER_THREADS = t[1];
   clp.COUNTING_THREADS = t[2];
   clp.PER_FILE_READERS = t[3] == 1;
   clp.ALLOWED_BARCODES = allowList;
   clp.BASE_RANGE = "1-4";
   Assert.assertEquals(clp.doWork(), 0);
   if (reference == null) {
    reference = clp.OUTPUT;
   } else {
    Assert.assertTrue(TestUtils.testMetricsFilesEqual(reference, clp.OUTPUT));
   }
  }
 }

 @DataProvider(name = "twoInputsDataProvider")
 public Object[][] twoInputsDataProvider() {
  return new Object[][] {{null}, {ALLOW_LIST}};
 }

 @Test
 public void testInvalidNumThreads() {
  final CountBarcodeSequences clp = new CountBarcodeSequences();
  clp.BARCODED_READ = 1;
  clp.OUTPUT = TestUtils.getTempReportFile("badThreads.", ".count_barcode_sequences_metrics");
  clp.INPUT = Collections.singletonList(PAIRED_BAM);
  clp.BASE_RANGE = "1-4";
  clp.NUM_THREADS = 0;
  final String[] errors = clp.customCommandLineValidation();
  Assert.assertNotNull(errors);
  Assert.assertTrue(Arrays.stream(errors).anyMatch(e -> e.contains("NUM_THREADS")));
 }

 @Test(dataProvider = "invalidThreadsDataProvider")
 public void testInvalidReaderAndCountingThreads(final Integer readerThreads, final Integer countingThreads) {
  final CountBarcodeSequences clp = new CountBarcodeSequences();
  clp.BARCODED_READ = 1;
  clp.OUTPUT = TestUtils.getTempReportFile("badReaderCountingThreads.", ".count_barcode_sequences_metrics");
  clp.INPUT = Collections.singletonList(PAIRED_BAM);
  clp.BASE_RANGE = "1-4";
  clp.READER_THREADS = readerThreads;
  clp.COUNTING_THREADS = countingThreads;
  final String[] errors = clp.customCommandLineValidation();
  Assert.assertNotNull(errors);
  Assert.assertTrue(Arrays.stream(errors).anyMatch(e -> e.contains("READER_THREADS")));
 }

 @DataProvider(name = "invalidThreadsDataProvider")
 public Object[][] invalidThreadsDataProvider() {
  return new Object[][] {{2, null}, {null, 1}, {0, 1}, {2, -1}};
 }

 private static CountBarcodeSequences newCommand(final int inputs, final int numThreads) {
  final CountBarcodeSequences clp = new CountBarcodeSequences();
  clp.BARCODED_READ = 1;
  clp.INPUT = new ArrayList<>(Collections.nCopies(inputs, PAIRED_BAM));
  clp.NUM_THREADS = numThreads;
  clp.BASE_RANGE = "1-4";
  return clp;
 }

 /** With no PER_FILE_READERS or READER_THREADS given, the mode and the split follow the number of inputs and NUM_THREADS. */
 @Test(dataProvider = "autoPlanDataProvider")
 public void testAutoPlan(final int inputs, final int numThreads, final int perFileThreads, final int readers, final int counters) {
  final CountBarcodeSequences.ThreadPlan plan = newCommand(inputs, numThreads).planThreads();
  Assert.assertEquals(plan, new CountBarcodeSequences.ThreadPlan(perFileThreads, readers, counters));
 }

 @DataProvider(name = "autoPlanDataProvider")
 public Object[][] autoPlanDataProvider() {
  // {inputs, NUM_THREADS, per-file threads, pool readers, pool counters}; per-file threads 0 = pooled reader
  return new Object[][] {
          {1, 8, 0, 6, 2},   // a single input is never split per file
          {8, 8, 8, 0, 0},   // one round
          {8, 4, 4, 0, 0},   // two rounds
          {8, 6, 4, 0, 0},   // 6 threads would take 2 rounds as 4 do
          {8, 2, 0, 2, 0},   // 4 inputs per thread: pool; up to 3 threads all read and the main thread counts
          {9, 3, 0, 3, 0},   // exactly 3 inputs per thread: pool
          {3, 8, 0, 6, 2},   // per-file would use fewer than half the threads
          {12, 4, 0, 3, 1},  // pool: 1 counter per 4 threads
  };
 }

 /** Explicit settings win over the automatic choice. */
 @Test
 public void testExplicitPlanOverridesAuto() {
  final CountBarcodeSequences perFile = newCommand(1, 4);
  perFile.PER_FILE_READERS = true;
  Assert.assertEquals(perFile.planThreads(), new CountBarcodeSequences.ThreadPlan(4, 0, 0));
  final CountBarcodeSequences pool = newCommand(8, 8);
  pool.PER_FILE_READERS = false;
  Assert.assertEquals(pool.planThreads(), new CountBarcodeSequences.ThreadPlan(0, 6, 2));
  final CountBarcodeSequences split = newCommand(8, 8);
  split.READER_THREADS = 3;
  split.COUNTING_THREADS = 1;
  Assert.assertEquals(split.planThreads(), new CountBarcodeSequences.ThreadPlan(0, 3, 1));
 }

 /** The automatic choice gives the same counts in both modes: 7 inputs go to the pool on 2 threads and to per-file on 3 and 7. */
 @Test(dataProvider = "twoInputsDataProvider")
 public void testAutoModesAgree(final File allowList) throws FileNotFoundException {
  File reference = null;
  for (final int threads : new int[] {1, 2, 3, 7}) {
   final CountBarcodeSequences clp = newCommand(7, threads);
   clp.OUTPUT = TestUtils.getTempReportFile("auto" + threads + ".", ".count_barcode_sequences_metrics");
   clp.ALLOWED_BARCODES = allowList;
   Assert.assertEquals(clp.doWork(), 0);
   if (reference == null) {
    reference = clp.OUTPUT;
   } else {
    Assert.assertTrue(TestUtils.testMetricsFilesEqual(reference, clp.OUTPUT));
   }
  }
 }

 /** A barcode that cannot be packed (it has an N) is counted as not allowed, in every mode. */
 @Test(dataProvider = "allThreadModesDataProvider")
 public void testBarcodeWithNAndAllowList(final Boolean perFile, final int threads) throws IOException {
  final File bam = File.createTempFile("nbarcode.", ".sam");
  bam.deleteOnExit();
  final SAMFileHeader header = new SAMFileHeader();
  try (SAMFileWriter writer = new SAMFileWriterFactory().makeSAMWriter(header, true, bam)) {
   for (final String bases : new String[] {"TACAGG", "TACAGG", "TACNGG", "TATGGG"}) {
    final SAMRecord rec = new SAMRecord(header);
    rec.setReadName("r" + bases + writer.hashCode());
    rec.setReadUnmappedFlag(true);
    rec.setReadPairedFlag(true);
    rec.setFirstOfPairFlag(true);
    rec.setMateUnmappedFlag(true);
    rec.setReadString(bases);
    rec.setBaseQualityString("I".repeat(bases.length()));
    writer.addAlignment(rec);
   }
  }
  final CountBarcodeSequences clp = newCommand(1, threads);
  clp.INPUT = Collections.singletonList(bam);
  clp.PER_FILE_READERS = perFile;
  clp.ALLOWED_BARCODES = ALLOW_LIST;
  clp.OUTPUT = TestUtils.getTempReportFile("nbarcode.", ".count_barcode_sequences_metrics");
  Assert.assertEquals(clp.doWork(), 0);
  final List<String> lines = Files.readAllLines(clp.OUTPUT.toPath());
  Assert.assertTrue(lines.contains("4\t1"), "NUM_READ_PAIRS 4, NUM_NOT_ALLOWED 1 (the N): " + lines);
  Assert.assertTrue(lines.contains("TACA\t2"), lines.toString());
  Assert.assertTrue(lines.contains("TATG\t1"), lines.toString());
  Assert.assertFalse(lines.stream().anyMatch(l -> l.startsWith("TACN")), lines.toString());
 }

 @DataProvider(name = "allThreadModesDataProvider")
 public Object[][] allThreadModesDataProvider() {
  return new Object[][] {{null, 1}, {null, 4}, {true, 2}, {false, 4}};
 }
}
