package org.broadinstitute.dropseqrna.utils.io;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Random;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.TimeUnit;

public class ParallelBamWriterTest {

    private static final File TEST_BAM = new File("testdata/org/broadinstitute/dropseq/metrics/NucBYReg4Reg.MOUSE.GCTAAGTAAGAT.Elp2.fixed.bam");
    /** Small batches, so that a few thousand records are many batches. */
    private static final int BATCH = 50;
    private static final int COPIES = 100;
    private static final int LEVEL = 1;

    private static SAMFileHeader readHeader() throws IOException {
        try (SamReader reader = SamReaderFactory.makeDefault().open(TEST_BAM)) {
            return reader.getFileHeader();
        }
    }

    /**
     * The test file's reads, COPIES times, in file order (so coordinate sorted within a copy only).  The first
     * copy is untouched, so htsjdk writes those records from their original bytes; the others get a new name and
     * a tag, so they are encoded field by field and every record is distinguishable.
     */
    private static List<SAMRecord> makeRecords() throws IOException {
        final List<SAMRecord> result = new ArrayList<>();
        for (int copy = 0; copy < COPIES; copy++) {
            try (SamReader reader = SamReaderFactory.makeDefault().open(TEST_BAM)) {
                for (final SAMRecord rec : reader) {
                    if (copy > 0) {
                        rec.setReadName(rec.getReadName() + "_" + copy);
                        rec.setAttribute("ZZ", copy);
                    }
                    result.add(rec);
                }
            }
        }
        return result;
    }

    private static File tempBam(final String name) throws IOException {
        final File f = File.createTempFile("ParallelBamWriterTest." + name + ".", ".bam");
        f.deleteOnExit();
        return f;
    }

    /** The records of a BAM as SAM text, after checking its header against the one given to the writer. */
    private static List<String> readBack(final File bam, final SAMFileHeader writtenHeader) throws IOException {
        final List<String> result = new ArrayList<>();
        try (SamReader reader = SamReaderFactory.makeDefault().open(bam)) {
            // Writing a header records the current SAM version in it, so compare the header minus that.
            final SAMFileHeader header = reader.getFileHeader();
            header.setAttribute(SAMFileHeader.VERSION_TAG, writtenHeader.getVersion());
            Assert.assertEquals(header, writtenHeader);
            for (final SAMRecord rec : reader) result.add(rec.getSAMString());
        }
        return result;
    }

    private static void writeAll(final SAMFileWriter writer, final List<SAMRecord> records) {
        for (final SAMRecord rec : records) writer.addAlignment(rec);
        writer.close();
    }

    @Test
    public void testSameRecordsAsHtsjdkWriter() throws IOException {
        final SAMFileHeader header = readHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final File expected = tempBam("expected");
        writeAll(new SAMFileWriterFactory().setCreateIndex(false).setCreateMd5File(false).makeBAMWriter(header, true, expected), makeRecords());
        final File actual = tempBam("actual");
        writeAll(ParallelBamWriter.create(header, true, actual, 4, LEVEL, BATCH, 500000), makeRecords());

        final List<String> expectedRecords = readBack(expected, header);
        Assert.assertEquals(expectedRecords.size(), COPIES * 41);
        Assert.assertEquals(readBack(actual, header), expectedRecords);
    }

    /** Unsorted input to a sorting writer, with so few records in memory that the sort spills to disk. */
    @Test
    public void testSortingWriter() throws IOException {
        final SAMFileHeader header = readHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final List<SAMRecord> forExpected = makeRecords();
        final List<SAMRecord> forActual = makeRecords();
        Collections.shuffle(forExpected, new Random(1));
        Collections.shuffle(forActual, new Random(1));
        final File expected = tempBam("sortedExpected");
        writeAll(new SAMFileWriterFactory().setCreateIndex(false).setCreateMd5File(false).setMaxRecordsInRam(300)
                .makeBAMWriter(header, false, expected), forExpected);
        final File actual = tempBam("sortedActual");
        writeAll(ParallelBamWriter.create(header, false, actual, 4, LEVEL, BATCH, 300), forActual);

        final List<String> expectedRecords = readBack(expected, header);
        Assert.assertEquals(expectedRecords.size(), COPIES * 41);
        Assert.assertEquals(readBack(actual, header), expectedRecords);
    }

    /** Batch 0 is held back until a later batch has been encoded; the file must still be in input order. */
    @Test
    public void testOrderWhenBatchesFinishOutOfOrder() throws IOException {
        final SAMFileHeader header = readHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final List<SAMRecord> records = makeRecords();
        final List<String> expectedRecords = new ArrayList<>();
        for (final SAMRecord rec : records) expectedRecords.add(rec.getSAMString());

        final File actual = tempBam("outOfOrder");
        final ParallelBamWriter writer = ParallelBamWriter.create(header, true, actual, 4, LEVEL, BATCH, 500000);
        final CountDownLatch laterBatchStarted = new CountDownLatch(1);
        final boolean[] batchZeroWaited = {false};
        writer.beforeBatchEncode = index -> {
            if (index == 3) laterBatchStarted.countDown();
            if (index == 0) {
                try {
                    batchZeroWaited[0] = laterBatchStarted.await(30, TimeUnit.SECONDS);
                } catch (InterruptedException e) {
                    throw new RuntimeException(e);
                }
            }
        };
        writeAll(writer, records);
        Assert.assertTrue(batchZeroWaited[0], "batch 0 should have been encoded after batch 3 started");
        Assert.assertEquals(readBack(actual, header), expectedRecords);
    }

    @Test(timeOut = 60000)
    public void testWorkerFailureIsRethrown() throws IOException {
        final SAMFileHeader header = readHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final ParallelBamWriter writer = ParallelBamWriter.create(header, true, tempBam("failure"), 2, LEVEL, BATCH, 500000);
        writer.beforeBatchEncode = index -> {
            if (index == 1) throw new IllegalStateException("planted failure");
        };
        final List<SAMRecord> records = makeRecords();
        final RuntimeException thrown = Assert.expectThrows(RuntimeException.class, () -> writeAll(writer, records));
        Assert.assertEquals(thrown.getCause().getMessage(), "planted failure");
        // close() reports the failure again, and still shuts the writer down.
        Assert.assertSame(Assert.expectThrows(RuntimeException.class, writer::close), thrown);
    }

    /** No records, and the cases in which open() hands back htsjdk's own writer: each must give a readable file. */
    @Test
    public void testEmptyFileAndFallbacks() throws IOException {
        final SAMFileHeader header = readHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);

        final File empty = tempBam("empty");
        final SAMFileWriter parallel = ParallelBamWriter.open(header, true, empty, 4, LEVEL, false, false);
        Assert.assertTrue(parallel instanceof ParallelBamWriter);
        parallel.close();
        Assert.assertTrue(readBack(empty, header).isEmpty());

        final File oneThread = tempBam("oneThread");
        final SAMFileWriter stock = ParallelBamWriter.open(header, true, oneThread, 1, LEVEL, false, false);
        Assert.assertFalse(stock instanceof ParallelBamWriter);
        writeAll(stock, makeRecords());
        Assert.assertEquals(readBack(oneThread, header).size(), COPIES * 41);

        final File withMd5 = tempBam("withMd5");
        final SAMFileWriter md5 = ParallelBamWriter.open(header, true, withMd5, 4, LEVEL, false, true);
        Assert.assertFalse(md5 instanceof ParallelBamWriter);
        md5.close();
        final File md5File = new File(withMd5.getPath() + ".md5");
        md5File.deleteOnExit();
        Assert.assertTrue(md5File.exists());

        Assert.assertThrows(IllegalArgumentException.class, () -> ParallelBamWriter.open(header, true, empty, 0, LEVEL, false, false));
    }

    /** A name that does not end in .bam, and a requested index, both fall back to htsjdk's writer, which still writes everything. */
    @Test
    public void testFallbackForNameAndIndex() throws IOException {
        final SAMFileHeader header = readHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final List<SAMRecord> records = makeRecords();

        final File sam = File.createTempFile("ParallelBamWriterTest.name.", ".sam");
        sam.deleteOnExit();
        final SAMFileWriter samWriter = ParallelBamWriter.open(header, true, sam, 4, LEVEL, false, false);
        Assert.assertFalse(samWriter instanceof ParallelBamWriter);
        writeAll(samWriter, records);
        Assert.assertEquals(readBack(sam, header).size(), COPIES * 41);

        final SAMFileHeader coordinateHeader = readHeader();
        coordinateHeader.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final File indexed = tempBam("indexed");
        final SAMFileWriter indexedWriter = ParallelBamWriter.open(coordinateHeader, false, indexed, 4, LEVEL, true, false);
        Assert.assertFalse(indexedWriter instanceof ParallelBamWriter);
        indexedWriter.close();
        final File index = new File(indexed.getPath().replaceAll("\\.bam$", ".bai"));
        index.deleteOnExit();
        Assert.assertTrue(index.exists());
    }

    /** The four-argument open() takes its settings from the process-wide defaults. */
    @Test
    public void testOpenWithDefaults() throws IOException {
        final SAMFileHeader header = readHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final File bam = tempBam("defaults");
        final SAMFileWriter writer = ParallelBamWriter.open(header, true, bam, 3);
        writeAll(writer, makeRecords());
        Assert.assertEquals(readBack(bam, header).size(), COPIES * 41);
    }
}
