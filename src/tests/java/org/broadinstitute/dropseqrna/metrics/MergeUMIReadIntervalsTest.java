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
package org.broadinstitute.dropseqrna.metrics;

import htsjdk.samtools.util.RuntimeIOException;
import org.broadinstitute.dropseqrna.utils.TestUtils;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;

public class MergeUMIReadIntervalsTest {

 private static final File SECOND_FILE_TO_MERGE = new File(GatherUMIReadIntervalsTest.TEST_DATA_DIR, "GatherUMIReadIntervalsTest.2.tsv");
 public static final List<File> INPUT_FILES = Arrays.asList(GatherUMIReadIntervalsTest.EXPECTED_REPORT, SECOND_FILE_TO_MERGE);
 private static final File EXPECTED_MERGED_REPORT = new File(GatherUMIReadIntervalsTest.TEST_DATA_DIR, "MergeUMIReadIntervalsTest.tsv");

 @Test
 public void testBasic() {
  testHelper(INPUT_FILES, false, 1, null, null);
 }

 @Test
 public void testThreads() {
  testHelper(INPUT_FILES, false, 4, null, null);
 }

 // Fewer reader threads than input files
 @Test
 public void testSingleReaderThread() {
  testHelper(INPUT_FILES, false, 1, 1, 2);
 }

 // Cells of the second input sort between the cells of the first input: all rows of a cell must stay together
 @Test
 public void testInterleavedCells() throws IOException {
  final String header = "Cell_Barcode\tGene\tMolecular_Barcode";
  final File first = TestUtils.getTempReportFile("MergeUMIReadIntervalsTest.first.", ".tsv");
  final File second = TestUtils.getTempReportFile("MergeUMIReadIntervalsTest.second.", ".tsv");
  Files.write(first.toPath(), Arrays.asList(header, "AAA\tg1\tu1", "AAA\tg2\tu2", "CCC\tg1\tu3", "CCC\tg2\tu4"));
  Files.write(second.toPath(), Arrays.asList(header, "BBB\tg1\tu5", "BBB\tg2\tu6", "DDD\tg1\tu7"));
  for (final int threads : new int[]{1, 4}) {
   final MergeUMIReadIntervals clp = new MergeUMIReadIntervals();
   clp.INPUT = Arrays.asList(first, second);
   clp.OUTPUT = TestUtils.getTempReportFile("MergeUMIReadIntervalsTest.", ".tsv");
   clp.NUM_THREADS = threads;
   Assert.assertEquals(clp.doWork(), 0);
   final List<String> cells;
   try (java.util.stream.Stream<String> lines = new htsjdk.samtools.util.BufferedLineReader(
           htsjdk.samtools.util.IOUtil.openFileForReading(clp.OUTPUT)).lines()) {
    cells = lines.filter(l -> !l.startsWith("#") && !l.startsWith("Cell_Barcode")).map(l -> l.split("\t")[0]).collect(Collectors.toList());
   }
   Assert.assertEquals(cells, Arrays.asList("AAA", "AAA", "BBB", "BBB", "CCC", "CCC", "DDD"));
  }
 }

 @Test
 public void testInvalidThreadArguments() {
  final MergeUMIReadIntervals clp = new MergeUMIReadIntervals();
  clp.NUM_THREADS = 0;
  Assert.assertNotNull(clp.customCommandLineValidation());
  clp.NUM_THREADS = 2;
  clp.READER_THREADS = 1;
  Assert.assertNotNull(clp.customCommandLineValidation());
  clp.WRITER_THREADS = 0;
  Assert.assertNotNull(clp.customCommandLineValidation());
  clp.WRITER_THREADS = 1;
  Assert.assertNull(clp.customCommandLineValidation());
 }

 @Test
 public void testDeleteInputs() {
  final List<File> copiedInputFiles = INPUT_FILES.stream().map(f ->
  {
   final File copiedFile = TestUtils.getTempReportFile("MergeUMIReadIntervalsTest.", ".tsv");
   try {
    Files.copy(f.toPath(), copiedFile.toPath(), StandardCopyOption.REPLACE_EXISTING);
   } catch (IOException e) {
    throw new RuntimeIOException(e);
   }
   return copiedFile;
  }).collect(Collectors.toList());
  testHelper(copiedInputFiles, true, 1, null, null);
  copiedInputFiles.forEach(f -> Assert.assertFalse(f.exists()));
 }

 private void testHelper(final List<File> inputs, boolean deleteInputs, final int numThreads,
                         final Integer readerThreads, final Integer writerThreads) {
  final MergeUMIReadIntervals clp = new MergeUMIReadIntervals();
  clp.INPUT = inputs;
  clp.OUTPUT = TestUtils.getTempReportFile("MergeUMIReadIntervalsTest.", ".tsv");
  clp.DELETE_INPUTS = deleteInputs;
  clp.NUM_THREADS = numThreads;
  clp.READER_THREADS = readerThreads;
  clp.WRITER_THREADS = writerThreads;
  Assert.assertEquals(clp.doWork(), 0);
  Assert.assertTrue(TestUtils.testFilesSame(EXPECTED_MERGED_REPORT, clp.OUTPUT));

 }
}
