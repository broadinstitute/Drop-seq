/*
 * MIT License
 *
 * Copyright 2017 Broad Institute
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
package org.broadinstitute.dropseqrna.barnyard;

import java.io.File;
import java.io.IOException;
import java.lang.reflect.Field;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;

import org.apache.commons.io.FileUtils;
import org.broadinstitute.dropseqrna.metrics.MergeRnaSeqMetrics;
import org.testng.Assert;
import org.testng.annotations.Test;

import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.metrics.MetricsFile;
import htsjdk.samtools.util.IOUtil;
import picard.analysis.CollectRnaSeqMetrics;
import picard.analysis.RnaSeqMetrics;
import picard.analysis.directed.RnaSeqMetricsCollector;

public class SingleCellRnaSeqMetricsCollectorTest {

	/**
	 * Data for this test is generated from the following procedure (data is from the Barnyard_Runs2014/9-27-14_NextSeq/bams directory):
	 * /broad/mccarroll/software/dropseq/prod/BamTagHistogram I=/broad/mccarroll/evan/Barnyard_Runs2015/4-19-15_NextSeq/mm10/bams/P3Bipolars.bam O=P3Bipolars_reads_histogram.txt TAG=XC READ_QUALITY=10
	 * head -n 10 P3Bipolars_reads_histogram.txt |cut -f 2 |tail -n 2 > 2mouse_cells.txt
	 * /broad/mccarroll/software/dropseq/jn_branch/FilterBamByTag I=/broad/mccarroll/evan/Barnyard_Runs2015/4-19-15_NextSeq/mm10/bams/P3Bipolars.bam O=2MouseCells.bam TAG=XC TAG_VALUES_FILE=2mouse_cells.txt
	 * java -jar /seq/software/picard/current/bin/picard.jar DownsampleSam I=2MouseCells.bam O=2MouseCells.bam_downsampled.bam P=0.05
	 * /broad/mccarroll/software/dropseq/jn_branch/FilterBamByTag I=2MouseCells.bam_downsampled.bam O=2MouseCells.bam_downsampled_CGTCACTTGCAC.bam TAG=XC TAG_VALUE=CGTCACTTGCAC
	 * /broad/mccarroll/software/dropseq/jn_branch/FilterBamByTag I=2MouseCells.bam_downsampled.bam O=2MouseCells.bam_downsampled_TTCGCCCGGCTT.bam TAG=XC TAG_VALUE=TTCGCCCGGCTT
	 * java -jar /seq/software/picard/current/bin/picard.jar CollectRnaSeqMetrics I=2MouseCells.bam_downsampled_TTCGCCCGGCTT.bam O=TTCGCCCGGCTT.rna_seq_metrics.txt REF_FLAT=/broad/mccarroll/software/metadata/individual_reference/mm10/mm10.refFlat RIBOSOMAL_INTERVALS=/broad/mccarroll/software/metadata/individual_reference/mm10/mm10.rRNA.intervals STRAND_SPECIFICITY=NONE
	 * java -jar /seq/software/picard/current/bin/picard.jar CollectRnaSeqMetrics I=2MouseCells.bam_downsampled_CGTCACTTGCAC.bam O=CGTCACTTGCAC.rna_seq_metrics.txt REF_FLAT=/broad/mccarroll/software/metadata/individual_reference/mm10/mm10.refFlat RIBOSOMAL_INTERVALS=/broad/mccarroll/software/metadata/individual_reference/mm10/mm10.rRNA.intervals STRAND_SPECIFICITY=NONE
	 * /broad/mccarroll/software/dropseq/prod/SingleCellRnaSeqMetricsCollector I=2MouseCells.bam_downsampled.bam O=2MouseCells.bam_downsampled.rna_seq_metrics.txt CELL_BARCODE_TAG=XC ANNOTATIONS_FILE=/broad/mccarroll/software/metadata/individual_reference/mm10/mm10.refFlat RIBOSOMAL_INTERVALS=/broad/mccarroll/software/metadata/individual_reference/mm10/mm10.rRNA.intervals NUM_CORE_BARCODES=2 READ_MQ=0
	 *
	 */

	private File IN_BAM=  new File("testdata/org/broadinstitute/transcriptome/barnyard/2MouseCells.bam_downsampled.bam");

	@Test(enabled=true)
	public void test1() {
		SingleCellRnaSeqMetricsCollector c = new SingleCellRnaSeqMetricsCollector();
		String cellBarcodeTag = "XC";
		List<String> cellBarcodes = new ArrayList<>();
		cellBarcodes.add("TTCGCCCGGCTT");
		cellBarcodes.add("CGTCACTTGCAC");

		File inBAM=  new File("testdata/org/broadinstitute/transcriptome/barnyard/2MouseCells.bam_downsampled.bam");
		File annotationsFile = new File ("testdata/org/broadinstitute/transcriptome/barnyard/mm10.refFlat.gz");
		File rRNAIntervalsFile = new File ("testdata/org/broadinstitute/transcriptome/barnyard/mm10.rRNA.intervals");
		int readMQ=0;

		// c.MT_SEQUENCE=Arrays.asList("MT");
		RnaSeqMetricsCollector collector = c.getRNASeqMetricsCollector(cellBarcodeTag, cellBarcodes, Arrays.asList(inBAM),
	    		RnaSeqMetricsCollector.StrandSpecificity.NONE,0.8, readMQ, annotationsFile, rRNAIntervalsFile);

		final MetricsFile<RnaSeqMetrics, Integer> file = new MetricsFile<>();
		collector.addAllLevelsToFile(file);
		List<RnaSeqMetrics> metrics =  file.getMetrics();

		for (RnaSeqMetrics m: metrics) {
			if (m.SAMPLE.equals("TTCGCCCGGCTT")) {
				Assert.assertEquals(149785, m.PF_BASES);
				Assert.assertEquals(107319, m.PF_ALIGNED_BASES);
				Assert.assertEquals(Long.valueOf(761), m.RIBOSOMAL_BASES);
				Assert.assertEquals(53790L, m.CODING_BASES);
				Assert.assertEquals(26818L, m.UTR_BASES);
				Assert.assertEquals(9804L, m.INTRONIC_BASES);
				Assert.assertEquals(16146L, m.INTERGENIC_BASES);
			}
			if (m.SAMPLE.equals("CGTCACTTGCAC")) {
				Assert.assertEquals(163896, m.PF_BASES);
				Assert.assertEquals(120171, m.PF_ALIGNED_BASES);
				Assert.assertEquals(Long.valueOf(338), m.RIBOSOMAL_BASES);
				Assert.assertEquals(50169L, m.CODING_BASES);
				Assert.assertEquals(39045L, m.UTR_BASES);
				Assert.assertEquals(10622L, m.INTRONIC_BASES);
				Assert.assertEquals(19997L, m.INTERGENIC_BASES);
			}
		}
	}

	@Test(enabled=true)
	public void testDoWork() {
		SingleCellRnaSeqMetricsCollector c = new SingleCellRnaSeqMetricsCollector();

		File annotationsFile = new File ("testdata/org/broadinstitute/transcriptome/barnyard/mm10.refFlat.gz");
		File rRNAIntervalsFile = new File ("testdata/org/broadinstitute/transcriptome/barnyard/mm10.rRNA.intervals");
		File cellBarcodeFile=new File ("testdata/org/broadinstitute/transcriptome/barnyard/SingleCellRnaSeqMetricsCollector.cellBarcodes.txt");
		File expectedOutFile=new File ("testdata/org/broadinstitute/transcriptome/barnyard/SingleCellRnaSeqMetricsCollector.expected_output.txt");

		File outFile=null;
		try {
			outFile = File.createTempFile("SingleCellRnaSeqMetricsCollector.", ".output.txt");
		} catch (IOException e) {
			e.printStackTrace();
		}

		outFile.deleteOnExit();

		c.INPUT=Arrays.asList(this.IN_BAM);
		c.MT_SEQUENCE=Arrays.asList("MT");
		c.OUTPUT=outFile;
		c.ANNOTATIONS_FILE=annotationsFile;
		c.RIBOSOMAL_INTERVALS=rRNAIntervalsFile;
		c.STRAND_SPECIFICITY = RnaSeqMetricsCollector.StrandSpecificity.NONE;
		c.CELL_BC_FILE=cellBarcodeFile;
		c.READ_MQ=0;
		int r = c.doWork();
		Assert.assertTrue(r==0);

		try {
			Assert.assertTrue (FileUtils.contentEquals(outFile, expectedOutFile));
		} catch (IOException e) {
			// TODO Auto-generated catch block
			e.printStackTrace();
		}
	}

	@Test
	public void testDoWorkNoMT() throws IOException {
		final SingleCellRnaSeqMetricsCollector c = new SingleCellRnaSeqMetricsCollector();

		final File annotationsFile = new File("testdata/org/broadinstitute/transcriptome/barnyard/mm10.refFlat.gz");
		final File rRNAIntervalsFile = new File(
				"testdata/org/broadinstitute/transcriptome/barnyard/mm10.rRNA.intervals");
		final File cellBarcodeFile = new File(
				"testdata/org/broadinstitute/transcriptome/barnyard/SingleCellRnaSeqMetricsCollector.cellBarcodes.txt");
		final File expectedOutFile = new File(
				"testdata/org/broadinstitute/transcriptome/barnyard/SingleCellRnaSeqMetricsCollector.expected_output_no_mt_sequence.txt");

		final File outFile = File.createTempFile("SingleCellRnaSeqMetricsCollector.", ".output.txt");
		outFile.deleteOnExit();

		c.INPUT = Arrays.asList(this.IN_BAM);
		c.OUTPUT = outFile;
		c.ANNOTATIONS_FILE = annotationsFile;
		c.RIBOSOMAL_INTERVALS = rRNAIntervalsFile;
		c.STRAND_SPECIFICITY = RnaSeqMetricsCollector.StrandSpecificity.NONE;
		c.CELL_BC_FILE = cellBarcodeFile;
		c.READ_MQ = 0;
		int r = c.doWork();
        Assert.assertEquals(r, 0);
		Assert.assertTrue(FileUtils.contentEquals(outFile, expectedOutFile));
	}

	@Test
	public void testDoWorkThreaded() throws IOException {
		final File expectedOutFile = new File(
				"testdata/org/broadinstitute/transcriptome/barnyard/SingleCellRnaSeqMetricsCollector.expected_output.txt");
		for (final int threads : new int[] { 2, 4 }) {
			final SingleCellRnaSeqMetricsCollector c = new SingleCellRnaSeqMetricsCollector();
			final File outFile = File.createTempFile("SingleCellRnaSeqMetricsCollector.", ".output.txt");
			outFile.deleteOnExit();
			c.INPUT = Arrays.asList(this.IN_BAM);
			c.MT_SEQUENCE = Arrays.asList("MT");
			c.OUTPUT = outFile;
			c.ANNOTATIONS_FILE = new File("testdata/org/broadinstitute/transcriptome/barnyard/mm10.refFlat.gz");
			c.RIBOSOMAL_INTERVALS = new File("testdata/org/broadinstitute/transcriptome/barnyard/mm10.rRNA.intervals");
			c.STRAND_SPECIFICITY = RnaSeqMetricsCollector.StrandSpecificity.NONE;
			c.CELL_BC_FILE = new File("testdata/org/broadinstitute/transcriptome/barnyard/SingleCellRnaSeqMetricsCollector.cellBarcodes.txt");
			c.READ_MQ = 0;
			c.NUM_THREADS = threads;
			Assert.assertEquals(c.doWork(), 0);
			Assert.assertTrue(FileUtils.contentEquals(outFile, expectedOutFile), "threads=" + threads);
		}
	}

	private static final String BARNYARD = "testdata/org/broadinstitute/transcriptome/barnyard/";

	/** The bulk output of a run on the test BAM with the given settings. */
	private RnaSeqMetrics runBulk(final File cellBarcodeFile, final int readMQ, final int readerThreads, final int workerThreads) throws IOException {
		return readSingleMetric(runBulkToFile(this.IN_BAM, cellBarcodeFile, readMQ, readerThreads, workerThreads));
	}

	private File runBulkToFile(final File bam, final File cellBarcodeFile, final int readMQ, final int readerThreads, final int workerThreads)
			throws IOException {
		final SingleCellRnaSeqMetricsCollector c = new SingleCellRnaSeqMetricsCollector();
		final File outFile = File.createTempFile("SingleCellRnaSeqMetricsCollector.", ".output.txt");
		final File bulkFile = File.createTempFile("SingleCellRnaSeqMetricsCollector.", ".bulk.txt");
		outFile.deleteOnExit();
		bulkFile.deleteOnExit();
		c.INPUT = Arrays.asList(bam);
		c.MT_SEQUENCE = Arrays.asList("MT");
		c.OUTPUT = outFile;
		c.OUTPUT_BULK = bulkFile;
		c.ANNOTATIONS_FILE = new File(BARNYARD + "mm10.refFlat.gz");
		c.RIBOSOMAL_INTERVALS = new File(BARNYARD + "mm10.rRNA.intervals");
		c.STRAND_SPECIFICITY = RnaSeqMetricsCollector.StrandSpecificity.NONE;
		c.CELL_BC_FILE = cellBarcodeFile;
		c.READ_MQ = readMQ;
		c.READER_THREADS = readerThreads;
		c.WORKER_THREADS = workerThreads;
		Assert.assertEquals(c.doWork(), 0);
		return bulkFile;
	}

	private static RnaSeqMetrics readSingleMetric(final File file) throws IOException {
		final MetricsFile<RnaSeqMetrics, Integer> metricsFile = new MetricsFile<>();
		metricsFile.read(IOUtil.openFileForBufferedReading(file));
		Assert.assertEquals(metricsFile.getMetrics().size(), 1);
		return metricsFile.getMetrics().get(0);
	}

	/** Every field except the coverage based MEDIAN_* ones, which the bulk output does not compute. */
	private static void assertSameMetrics(final RnaSeqMetrics actual, final RnaSeqMetrics expected, final String message)
			throws IllegalAccessException {
		for (final Field f : RnaSeqMetrics.class.getFields()) {
			if (f.getName().startsWith("MEDIAN_"))
				continue;
			Assert.assertEquals(f.get(actual), f.get(expected), message + " " + f.getName());
		}
	}

	/** Writes the reads of a BAM to two new BAMs by read name, as two slices of one library: all records of a read stay together. */
	private File[] splitBam(final File bam) throws IOException {
		final File[] parts = { File.createTempFile("SingleCellRnaSeqMetricsCollector.", ".part1.bam"),
				File.createTempFile("SingleCellRnaSeqMetricsCollector.", ".part2.bam") };
		try (SamReader reader = SamReaderFactory.makeDefault().open(bam);
				SAMFileWriter w1 = new SAMFileWriterFactory().makeBAMWriter(reader.getFileHeader(), true, parts[0]);
				SAMFileWriter w2 = new SAMFileWriterFactory().makeBAMWriter(reader.getFileHeader(), true, parts[1])) {
			for (final SAMRecord r : reader)
				((r.getReadName().hashCode() % 2 == 0) ? w1 : w2).addAlignment(r);
		}
		for (final File f : parts)
			f.deleteOnExit();
		return parts;
	}

	/** Slices of a library are merged with MergeRnaSeqMetrics: the merge of the bulk output of the parts is the bulk output of the whole. */
	@Test
	public void testBulkOfSlicesMergesToBulkOfWhole() throws Exception {
		final File cells = new File(BARNYARD + "SingleCellRnaSeqMetricsCollector.cellBarcodes.txt");
		final RnaSeqMetrics whole = runBulk(cells, 10, 1, 2);
		final File[] parts = splitBam(this.IN_BAM);
		final File merged = File.createTempFile("MergeRnaSeqMetrics.", ".merged.txt");
		merged.deleteOnExit();
		Assert.assertEquals(new MergeRnaSeqMetrics().instanceMain(new String[] {
				"--INPUT", runBulkToFile(parts[0], cells, 10, 1, 2).getPath(),
				"--INPUT", runBulkToFile(parts[1], cells, 10, 1, 2).getPath(),
				"--OUTPUT", merged.getPath() }), 0);
		assertSameMetrics(readSingleMetric(merged), whole, "merged slices");
	}

	private File cellBarcodeFileWithOneCell() throws IOException {
		final File f = File.createTempFile("SingleCellRnaSeqMetricsCollector.", ".cells.txt");
		f.deleteOnExit();
		Files.write(f.toPath(), Arrays.asList("TTCGCCCGGCTT"));
		return f;
	}

	@Test
	public void testBulkMatchesPicard() throws Exception {
		final File picardOut = File.createTempFile("CollectRnaSeqMetrics.", ".rna_metrics");
		picardOut.deleteOnExit();
		Assert.assertEquals(new CollectRnaSeqMetrics().instanceMain(new String[] {
				"--INPUT", this.IN_BAM.getPath(),
				"--OUTPUT", picardOut.getPath(),
				"--REF_FLAT", BARNYARD + "mm10.refFlat.gz",
				"--RIBOSOMAL_INTERVALS", BARNYARD + "mm10.rRNA.intervals",
				"--STRAND_SPECIFICITY", "NONE" }), 0);
		final RnaSeqMetrics expected = readSingleMetric(picardOut);
		Assert.assertTrue(expected.PF_BASES > 0);

		// One selected cell and a read MQ that leaves out some reads, so reads that are not used for the per-cell output are included.
		final File oneCell = cellBarcodeFileWithOneCell();
		for (final int[] threads : new int[][] { { 1, 0 }, { 1, 2 } }) {
			final String message = "workers=" + threads[1];
			assertSameMetrics(runBulk(oneCell, 10, threads[0], threads[1]), expected, message);
			assertSameMetrics(runBulk(new File(BARNYARD + "SingleCellRnaSeqMetricsCollector.cellBarcodes.txt"), 0, threads[0], threads[1]),
					expected, message + " both cells, MQ 0");
		}
	}

	@Test
	public void testBulkDoesNotChangePerCellOutput() throws IOException {
		final File expectedOutFile = new File(BARNYARD + "SingleCellRnaSeqMetricsCollector.expected_output.txt");
		final SingleCellRnaSeqMetricsCollector c = new SingleCellRnaSeqMetricsCollector();
		final File outFile = File.createTempFile("SingleCellRnaSeqMetricsCollector.", ".output.txt");
		final File bulkFile = File.createTempFile("SingleCellRnaSeqMetricsCollector.", ".bulk.txt");
		outFile.deleteOnExit();
		bulkFile.deleteOnExit();
		c.INPUT = Arrays.asList(this.IN_BAM);
		c.MT_SEQUENCE = Arrays.asList("MT");
		c.OUTPUT = outFile;
		c.OUTPUT_BULK = bulkFile;
		c.ANNOTATIONS_FILE = new File(BARNYARD + "mm10.refFlat.gz");
		c.RIBOSOMAL_INTERVALS = new File(BARNYARD + "mm10.rRNA.intervals");
		c.STRAND_SPECIFICITY = RnaSeqMetricsCollector.StrandSpecificity.NONE;
		c.CELL_BC_FILE = new File(BARNYARD + "SingleCellRnaSeqMetricsCollector.cellBarcodes.txt");
		c.READ_MQ = 0;
		c.NUM_THREADS = 3;
		Assert.assertEquals(c.doWork(), 0);
		Assert.assertTrue(FileUtils.contentEquals(outFile, expectedOutFile));
	}

	@Test
	public void testNumThreadsValidation() {
		final SingleCellRnaSeqMetricsCollector c = new SingleCellRnaSeqMetricsCollector();
		c.NUM_THREADS = 0;
		Assert.assertNotNull(c.customCommandLineValidation());
		c.NUM_THREADS = 2;
		Assert.assertNull(c.customCommandLineValidation());
	}

	@Test
	public void testGetCellBarcodes () {
		// test the alternate path for getting cell barcodes.
		SingleCellRnaSeqMetricsCollector c = new SingleCellRnaSeqMetricsCollector();
		List<String> cb = c.getCellBarcodes(null, Arrays.asList(this.IN_BAM), "XC", 0, 10);
		Assert.assertNotNull(cb);
		List<String> expected = Arrays.asList("CGTCACTTGCAC", "TTCGCCCGGCTT");
		Assert.assertEquals(expected, cb);

	}


}
