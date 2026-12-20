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

import htsjdk.samtools.BAMFileWriter;
import htsjdk.samtools.BAMRecordCodec;
import htsjdk.samtools.SAMException;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMFileWriterImpl;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.samtools.util.CloserUtil;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.Log;
import htsjdk.samtools.util.RuntimeIOException;

import java.io.BufferedOutputStream;
import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import java.util.function.IntConsumer;

/**
 * Writes a BAM file, encoding and compressing records on several threads.  Get one from {@link #open}.
 * <p>
 * The calling thread only collects records into batches.  A pool thread turns each batch into finished BGZF blocks:
 * htsjdk's {@link BAMRecordCodec} encodes the records and htsjdk's {@link BlockCompressedOutputStream} compresses
 * and frames them.  The calling thread then appends the blocks of each batch to the file, in the order the batches
 * were filled.  It is built only on htsjdk's public API.  This helps even at compression level 0, where encoding
 * the records, not compressing them, is most of the cost of writing.
 * <p>
 * The result is a valid BAM file with the same header and the same records in the same order as htsjdk's own writer
 * produces.  The compressed bytes differ, because BGZF blocks end where batches end.
 * <p>
 * As a subclass of {@link SAMFileWriterImpl} it sorts records that are not presorted and checks the order of
 * records that are, exactly as htsjdk's writers do.  Sorted output is encoded in parallel while the writer is closed.
 * <p>
 * Differences from htsjdk's BAM writer:
 * <ul>
 * <li>No BAM index and no MD5 file are made while writing.  {@link #open} returns htsjdk's writer when either is
 * requested.</li>
 * <li>A record is encoded some time after {@link #addAlignment}, on another thread.  Do not change a record after
 * adding it, and do not add one record object to two of these writers.</li>
 * <li>A failure on a pool thread is rethrown from a later {@link #addAlignment} or from {@link #close}.</li>
 * </ul>
 * Compression uses htsjdk's process-wide default deflater factory, which the Picard options --USE_JDK_DEFLATER and
 * --USE_JDK_INFLATER set.  At most {@code 2 * numThreads} batches are in flight, which bounds memory and applies
 * backpressure.  Not thread safe: add records from one thread.  {@link #close()} is required to finish the file.
 */
public class ParallelBamWriter extends SAMFileWriterImpl {

    private static final Log log = Log.getInstance(ParallelBamWriter.class);

    public static final int DEFAULT_BATCH_RECORDS = 1000;

    private static final int FILE_BUFFER_SIZE = 1024 * 1024;
    /** Starting size of a batch's output buffer, per record.  Only a guess: the buffer grows as needed. */
    private static final int BYTES_PER_RECORD_ESTIMATE = 400;

    private final OutputStream out;
    private final String filename;
    private final int level;
    private final int batchRecords;
    private final int maxInFlight;
    private final ExecutorService pool;
    private final ArrayDeque<Future<byte[]>> inFlight = new ArrayDeque<>();

    /** Each pool thread keeps one encoder for all its batches, so a deflater is not made and freed for every batch. */
    private final ThreadLocal<BatchEncoder> encoders = new ThreadLocal<>();
    private final List<BatchEncoder> allEncoders = Collections.synchronizedList(new ArrayList<>());

    private List<SAMRecord> batch;
    private int batchesSubmitted = 0;
    private RuntimeException failure = null;
    private boolean finished = false;

    /** Test hook: called with the batch index on the pool thread just before the batch is encoded. */
    volatile IntConsumer beforeBatchEncode = null;

    /**
     * Opens a BAM writer that uses the compression level, index and MD5 settings that Picard's command line set
     * (COMPRESSION_LEVEL, CREATE_INDEX, CREATE_MD5_FILE).
     *
     * @see #open(SAMFileHeader, boolean, File, int, int, boolean, boolean)
     */
    public static SAMFileWriter open(final SAMFileHeader header, final boolean presorted, final File output, final int numThreads) {
        return open(header, presorted, output, numThreads, IOUtil.getCompressionLevel(),
                SAMFileWriterFactory.getDefaultCreateIndexWhileWriting(), SAMFileWriterFactory.getDefaultCreateMd5File());
    }

    /**
     * Opens a writer for {@code output}.  The result is a ParallelBamWriter when {@code numThreads > 1}, the file
     * name ends in .bam, and neither an index nor an MD5 file is requested.  In every other case it is the writer
     * that htsjdk's SAMFileWriterFactory makes for these settings.
     *
     * @param presorted if false, records are sorted into the header's sort order before they are written
     * @param numThreads number of threads that encode and compress records
     * @param compressionLevel 0 to 9, as for Picard's COMPRESSION_LEVEL
     */
    public static SAMFileWriter open(final SAMFileHeader header, final boolean presorted, final File output, final int numThreads,
                                     final int compressionLevel, final boolean createIndex, final boolean createMd5) {
        if (numThreads < 1) throw new IllegalArgumentException("numThreads must be >= 1: " + numThreads);
        if (numThreads == 1 || createIndex || createMd5 || !output.getName().endsWith(".bam")) {
            if (numThreads > 1) {
                log.warn("Writing " + output.getName() + " with the htsjdk writer on one thread, not with " + numThreads
                        + " threads: " + (createIndex ? "an index" : createMd5 ? "an MD5 file" : "a name not ending in .bam")
                        + " was requested, and the parallel writer cannot provide it.");
            }
            return new SAMFileWriterFactory()
                    .setCreateIndex(createIndex)
                    .setCreateMd5File(createMd5)
                    .setCompressionLevel(compressionLevel)
                    .makeSAMOrBAMWriter(header, presorted, output);
        }
        return create(header, presorted, output, numThreads, compressionLevel, DEFAULT_BATCH_RECORDS,
                SAMFileWriterImpl.getDefaultMaxRecordsInRam());
    }

    /** Always a ParallelBamWriter.  Tests use this to choose the batch size and the number of records sorted in memory. */
    static ParallelBamWriter create(final SAMFileHeader header, final boolean presorted, final File output, final int numThreads,
                                    final int compressionLevel, final int batchRecords, final int maxRecordsInRam) {
        final OutputStream out;
        try {
            out = new BufferedOutputStream(Files.newOutputStream(output.toPath()), FILE_BUFFER_SIZE);
        } catch (IOException e) {
            throw new RuntimeIOException("Error opening " + output.getAbsolutePath(), e);
        }
        final ParallelBamWriter writer = new ParallelBamWriter(out, output.getAbsolutePath(), compressionLevel, numThreads, batchRecords);
        // The same steps, in the same order, as SAMFileWriterFactory takes for its own BAM writer.
        writer.setSortOrder(header.getSortOrder(), presorted);
        writer.setMaxRecordsInRam(maxRecordsInRam);
        writer.setHeader(header);
        return writer;
    }

    private ParallelBamWriter(final OutputStream out, final String filename, final int level, final int numThreads, final int batchRecords) {
        if (numThreads < 1) throw new IllegalArgumentException("numThreads must be >= 1: " + numThreads);
        if (batchRecords < 1) throw new IllegalArgumentException("batchRecords must be >= 1: " + batchRecords);
        this.out = out;
        this.filename = filename;
        this.level = level;
        this.batchRecords = batchRecords;
        this.maxInFlight = 2 * numThreads;
        this.batch = new ArrayList<>(batchRecords);
        this.pool = Executors.newFixedThreadPool(numThreads, r -> {
            final Thread t = new Thread(r, "ParallelBamWriter-encode");
            t.setDaemon(true);
            return t;
        });
    }

    /** Called once by setHeader, before any record.  htsjdk writes the header as complete BGZF blocks. */
    @Override
    protected void writeHeader(final SAMFileHeader header) {
        BAMFileWriter.writeHeader(out, header);
    }

    /** htsjdk deprecated this in favor of the method above, but still requires subclasses to implement it. */
    @Override
    @SuppressWarnings("deprecation")
    protected void writeHeader(final String textHeader) {
        writeHeader(getFileHeader());
    }

    /** Called by the calling thread for each record, in output order (after sorting, if this writer sorts). */
    @Override
    protected void writeAlignment(final SAMRecord record) {
        rethrowFailure();
        batch.add(record);
        if (batch.size() == batchRecords) submitBatch();
    }

    /** Called once by close(), after the last record. */
    @Override
    protected void finish() {
        if (finished) return;
        finished = true;
        try {
            rethrowFailure();
            if (!batch.isEmpty()) submitBatch();
            while (!inFlight.isEmpty()) writeOldest();
            writeToFile(endOfFileBlock());
            out.flush();
        } catch (IOException e) {
            throw new RuntimeIOException("Error writing " + filename, e);
        } finally {
            pool.shutdownNow();
            try {
                pool.awaitTermination(60, TimeUnit.SECONDS);
            } catch (InterruptedException e) {
                Thread.currentThread().interrupt();
            }
            // The pool threads have stopped.  Closing without the end-of-file block: the one that ends the file is written above.
            synchronized (allEncoders) {
                for (final BatchEncoder encoder : allEncoders) encoder.close();
            }
            CloserUtil.close(out);
        }
    }

    @Override
    protected String getFilename() {
        return filename;
    }

    private void rethrowFailure() {
        if (failure != null) throw failure;
    }

    private void submitBatch() {
        final List<SAMRecord> records = batch;
        final int index = batchesSubmitted++;
        batch = new ArrayList<>(batchRecords);
        inFlight.add(pool.submit(() -> encodeBatch(records, index)));
        while (inFlight.size() > maxInFlight) writeOldest();
    }

    /** Waits for the oldest batch and appends it to the file. */
    private void writeOldest() {
        final byte[] blocks;
        try {
            blocks = inFlight.poll().get();
        } catch (ExecutionException e) {
            failure = new SAMException("Error encoding records for " + filename, e.getCause());
            throw failure;
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            failure = new SAMException("Interrupted while encoding records for " + filename, e);
            throw failure;
        }
        writeToFile(blocks);
    }

    private void writeToFile(final byte[] blocks) {
        try {
            out.write(blocks);
        } catch (IOException e) {
            failure = new RuntimeIOException("Error writing " + filename, e);
            throw failure;
        }
    }

    private byte[] encodeBatch(final List<SAMRecord> records, final int index) throws IOException {
        final IntConsumer hook = beforeBatchEncode;
        if (hook != null) hook.accept(index);
        BatchEncoder encoder = encoders.get();
        if (encoder == null) {
            encoder = new BatchEncoder(getFileHeader(), level);
            encoders.set(encoder);
            allEncoders.add(encoder);
        }
        return encoder.encode(records);
    }

    /** The BGZF end-of-file block, made by htsjdk as the end of an otherwise empty stream. */
    private byte[] endOfFileBlock() throws IOException {
        final ByteArrayOutputStream bytes = new ByteArrayOutputStream(64);
        final BlockCompressedOutputStream bgzf = new BlockCompressedOutputStream(bytes, (Path) null, level);
        bgzf.close(true);
        return bytes.toByteArray();
    }

    /**
     * Encodes and compresses batches of records with htsjdk, on one thread.  The deflater and buffers are reused from
     * one batch to the next.  Each batch ends with {@link BlockCompressedOutputStream#flush()}, which completes the
     * BGZF block, so blocks end where batches end and the bytes of a batch do not depend on the batches before it.
     */
    private static final class BatchEncoder {
        private final ByteArrayOutputStream bytes = new ByteArrayOutputStream(DEFAULT_BATCH_RECORDS * BYTES_PER_RECORD_ESTIMATE);
        private final BlockCompressedOutputStream bgzf;
        private final BAMRecordCodec codec;

        // No file: the output goes to the byte array, and the Path is only used by htsjdk to name the stream.
        BatchEncoder(final SAMFileHeader header, final int level) {
            bgzf = new BlockCompressedOutputStream(bytes, (Path) null, level);
            // The codec is not thread safe, so each thread has its own.  Encoding only reads the header.
            codec = new BAMRecordCodec(header);
            codec.setOutputStream(bgzf);
        }

        byte[] encode(final List<SAMRecord> records) throws IOException {
            for (final SAMRecord record : records) codec.encode(record);
            bgzf.flush();
            final byte[] blocks = bytes.toByteArray();
            bytes.reset();
            return blocks;
        }

        void close() {
            try {
                bgzf.close(false);
            } catch (IOException e) {
                throw new RuntimeIOException(e);
            }
        }
    }
}
