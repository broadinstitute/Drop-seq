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
package org.broadinstitute.dropseqrna.vcftools;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.ArrayBlockingQueue;
import java.util.concurrent.BlockingQueue;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicReference;

import org.broadinstitute.dropseqrna.utils.io.ParallelBgzfOutputStream;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.Log;
import htsjdk.samtools.util.RuntimeIOException;
import htsjdk.tribble.Tribble;
import htsjdk.tribble.index.IndexFactory;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.tribble.readers.LineIterator;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder;
import htsjdk.variant.variantcontext.writer.Options;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.vcf.VCFCodec;
import htsjdk.variant.vcf.VCFEncoder;
import htsjdk.variant.vcf.VCFHeader;

/**
 * Writes a block-compressed VCF ({@code .vcf.gz}) with its tabix index ({@code .vcf.gz.tbi}), encoding the records on several
 * threads.  htsjdk's own writer encodes, compresses and indexes on one thread, and encoding 100s of genotypes per record
 * keeps that thread busy for the whole of a large output.
 * <p>
 * Nothing about the format is reimplemented.  Records are encoded by htsjdk's {@link VCFEncoder}, one per worker, the header
 * is written by htsjdk, the bytes are compressed into a standard BGZF file by {@link ParallelBgzfOutputStream}, and the
 * index is built by htsjdk's tabix index code once the file is complete.  The output is read by any VCF tool.
 * <p>
 * The calling thread only cuts the records into batches.  Batches are encoded by {@code encodeThreads} workers, and a
 * writer thread takes the encoded batches in the order they were added and writes them, compressing with
 * {@code compressThreads} threads (1 compresses on the writer thread).  At most a few batches per worker are in flight, so the
 * calling thread waits when the output is slower than it.
 * <p>
 * A failure on any thread is rethrown from {@link #add} or {@link #close}.  Not thread safe: call from one thread.
 * <p>
 * The records are read by several threads while they are encoded, and must not be modified after being added.  Their
 * genotypes are decoded by {@link #add} on the calling thread if they are still lazy.
 */
public class ParallelVariantContextWriter implements VariantContextWriter {
    private static final Log log = Log.getInstance(ParallelVariantContextWriter.class);
    private static final int DEFAULT_BATCH_RECORDS = 100;
    private static final int BATCHES_IN_FLIGHT_PER_ENCODE_THREAD = 4;

    // Distinct instance so no real batch can be mistaken for it.
    private final Object endMarker = new Object();
    private final Path output;
    private final int batchRecords;
    private final ParallelBgzfOutputStream stream;
    private final ExecutorService encoders;
    private final BlockingQueue<Object> encodedBatches;
    private final Thread writerThread;
    private final AtomicReference<Throwable> failure = new AtomicReference<>();
    private volatile VCFHeader header;
    // One encoder per worker thread, made when the worker first needs it, after the header is known.
    private final ThreadLocal<VCFEncoder> encoder = ThreadLocal.withInitial(() -> new VCFEncoder(this.header, false, false));
    private List<VariantContext> batch = new ArrayList<>();
    private boolean closed = false;

    /**
     * Returns the writer to use for {@code out}, or null if {@code out} is null.  The format (VCF, block-compressed VCF or BCF) comes
     * from the name of the file, as in htsjdk.  With more than one thread and a {@code .vcf.gz} file this is a parallel writer.  With
     * one thread, or for any other format, it is htsjdk's writer (on a background thread if there is more than one thread), so callers
     * never need to know the format.  The index is written beside the file, as htsjdk does: on the fly, or at {@link #close} for the
     * parallel writer.
     * <p>
     * With more than one thread the records passed to the writer must not be modified afterwards, and their genotypes should already be
     * decoded (as {@link ParallelVCFReader} does with more than one thread), so the writer threads never decode them.
     *
     * @param dictionary the sequence dictionary of the output, as htsjdk's writer wants it for its index
     * @param numThreads the threads the writer may use
     */
    public static VariantContextWriter create(final File out, final SAMSequenceDictionary dictionary, final int numThreads) {
        if (out == null)
            return null;
        if (numThreads > 1 && canWrite(out.toPath()))
            return new ParallelVariantContextWriter(out.toPath(), numThreads);
        return htsjdkWriter(out, dictionary, numThreads > 1);
    }

    /** htsjdk's writer for {@code out}, with its index written on the fly; optionally encoding and writing on a background thread. */
    static VariantContextWriter htsjdkWriter(final File out, final SAMSequenceDictionary dictionary, final boolean asyncIO) {
        final VariantContextWriterBuilder builder = new VariantContextWriterBuilder()
                .setReferenceDictionary(dictionary)
                .setOption(Options.INDEX_ON_THE_FLY).setBuffer(8192)
                .setOutputFile(out);
        if (asyncIO)
            builder.setOption(Options.USE_ASYNC_IO);
        return builder.build();
    }

    /** @return true if this class writes files like {@code output}, which is the case for {@code .vcf.gz}.  Other formats are written by htsjdk's writers. */
    public static boolean canWrite(final Path output) {
        return output.getFileName().toString().endsWith(".vcf.gz");
    }

    /**
     * Splits {@code numThreads} between encoding records (about two thirds, from profiling) and compressing them.
     * @param output the file to write, which must be one that {@link #canWrite}.
     * @param numThreads the threads to use, at least 2
     */
    public ParallelVariantContextWriter(final Path output, final int numThreads) {
        this(output, Math.max(1, numThreads - Math.max(1, numThreads / 3)), Math.max(1, numThreads / 3));
    }

    /**
     * @param output the file to write, which must end in {@code .vcf.gz}.  The index is written beside it, as {@code <output>.tbi}.
     * @param encodeThreads the number of threads that encode records
     * @param compressThreads the number of threads that compress the encoded text; 1 compresses on the writer thread
     */
    public ParallelVariantContextWriter(final Path output, final int encodeThreads, final int compressThreads) {
        this(output, encodeThreads, compressThreads, DEFAULT_BATCH_RECORDS);
    }

    ParallelVariantContextWriter(final Path output, final int encodeThreads, final int compressThreads, final int batchRecords) {
        if (!canWrite(output))
            throw new IllegalArgumentException("The output must be a .vcf.gz file: " + output);
        if (encodeThreads < 1 || compressThreads < 1 || batchRecords < 1)
            throw new IllegalArgumentException("Thread counts and the batch size must be at least 1.");
        this.output = output;
        this.batchRecords = batchRecords;
        log.info("Writing " + output + " with " + encodeThreads + " encoding and " + compressThreads + " compression threads");
        try {
            this.stream = new ParallelBgzfOutputStream(Files.newOutputStream(output), IOUtil.getCompressionLevel(), compressThreads);
        } catch (final IOException e) {
            throw new RuntimeIOException("Error opening " + output, e);
        }
        this.encoders = Executors.newFixedThreadPool(encodeThreads, r -> {
            final Thread t = new Thread(r, "ParallelVariantContextWriter-encode");
            t.setDaemon(true);
            return t;
        });
        this.encodedBatches = new ArrayBlockingQueue<>(BATCHES_IN_FLIGHT_PER_ENCODE_THREAD * encodeThreads);
        this.writerThread = new Thread(this::writeEncodedBatches, "ParallelVariantContextWriter-write");
        this.writerThread.setDaemon(true);
        this.writerThread.start();
    }

    @Override
    public void writeHeader(final VCFHeader header) {
        setHeader(header);
    }

    /** Writes the header.  Must be called once, before any record is added. */
    @Override
    public void setHeader(final VCFHeader header) {
        if (this.header != null)
            throw new IllegalStateException("The header was already written.");
        // htsjdk's own writer produces the header text, here into memory.
        final ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (VariantContextWriter headerWriter = new VariantContextWriterBuilder().setOutputVCFStream(bytes)
                .unsetOption(Options.INDEX_ON_THE_FLY).build()) {
            headerWriter.writeHeader(header);
        }
        // The writer thread is waiting for batches, so this is the first thing written.
        put(CompletableFuture.completedFuture(bytes.toByteArray()));
        this.header = header;
    }

    @Override
    public void add(final VariantContext vc) {
        if (this.header == null)
            throw new IllegalStateException("The header must be written before records are added.");
        rethrowFailure();
        // The encoding threads must not be the ones to decode lazy genotypes.
        vc.getGenotypes();
        this.batch.add(vc);
        if (this.batch.size() >= this.batchRecords)
            submitBatch();
    }

    /** @return true if a thread has failed; the failure is thrown by {@link #add} or {@link #close}. */
    @Override
    public boolean checkError() {
        return this.failure.get() != null;
    }

    /** Waits until everything is written, finishes the file, and writes the index. */
    @Override
    public void close() {
        if (this.closed)
            return;
        this.closed = true;
        if (!this.batch.isEmpty())
            submitBatch();
        put(this.endMarker);
        join(this.writerThread);
        this.encoders.shutdown();
        try {
            this.stream.close();
        } catch (final IOException e) {
            this.failure.compareAndSet(null, e);
        }
        rethrowFailure();
        writeIndex();
    }

    private void submitBatch() {
        final List<VariantContext> records = this.batch;
        this.batch = new ArrayList<>();
        put(this.encoders.submit(() -> encode(records)));
    }

    private byte[] encode(final List<VariantContext> records) {
        final VCFEncoder vcfEncoder = this.encoder.get();
        final StringBuilder text = new StringBuilder();
        for (final VariantContext vc : records) {
            try {
                vcfEncoder.write(text, vc);
            } catch (final IOException e) {
                throw new RuntimeIOException(e);
            }
            text.append('\n');
        }
        return text.toString().getBytes(VCFEncoder.VCF_CHARSET);
    }

    // Runs on the writer thread.  After a failure it keeps taking batches off the queue, without writing them,
    // so the calling thread never waits for a thread that has stopped.
    private void writeEncodedBatches() {
        while (true) {
            final Object item = take();
            if (item == this.endMarker)
                return;
            if (this.failure.get() != null)
                continue;
            try {
                @SuppressWarnings("unchecked")
                final byte[] bytes = ((Future<byte[]>) item).get();
                this.stream.write(bytes, 0, bytes.length);
            } catch (final ExecutionException e) {
                this.failure.compareAndSet(null, e.getCause());
            } catch (final Throwable t) {
                this.failure.compareAndSet(null, t);
            }
        }
    }

    private void writeIndex() {
        final long start = System.nanoTime();
        final var index = IndexFactory.createTabixIndex(this.output, new LocationOnlyVcfCodec(), TabixFormat.VCF,
                this.header.getSequenceDictionary());
        try {
            index.write(Tribble.tabixIndexPath(this.output));
        } catch (final IOException e) {
            throw new RuntimeIOException("Error writing the index of " + this.output, e);
        }
        log.info("Wrote the index of " + this.output + " in " + (System.nanoTime() - start) / 1_000_000_000 + " seconds");
    }

    private void rethrowFailure() {
        final Throwable t = this.failure.get();
        if (t != null)
            throw new RuntimeException("Writing " + this.output + " failed: " + t, t);
    }

    private Object take() {
        try {
            return this.encodedBatches.take();
        } catch (final InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    private void put(final Object item) {
        try {
            this.encodedBatches.put(item);
        } catch (final InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    private static void join(final Thread thread) {
        try {
            thread.join();
        } catch (final InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    /**
     * A VCF codec for building the index, which only needs where each record is.  htsjdk's codec parses every genotype of every
     * record, which with hundreds of samples is the whole cost of indexing (about 1000 s against 85 s for 20M records of 345
     * samples).  This codec has a header without samples and is given only the 8 fixed columns of each line, so the genotypes are
     * never parsed; the records are otherwise decoded by htsjdk, and the index is the same.
     */
    static class LocationOnlyVcfCodec extends VCFCodec {
        private static final int FIXED_COLUMNS = 8;

        @Override
        public Object readActualHeader(final LineIterator lineIterator) {
            final VCFHeader fullHeader = (VCFHeader) super.readActualHeader(lineIterator);
            setVCFHeader(new VCFHeader(fullHeader.getMetaDataInInputOrder()), getVersion());
            return fullHeader;
        }

        @Override
        public VariantContext decode(final String line) {
            int end = -1;
            for (int column = 0; column < FIXED_COLUMNS; column++) {
                end = line.indexOf('\t', end + 1);
                if (end < 0)
                    break;
            }
            return super.decode(end < 0 ? line : line.substring(0, end));
        }
    }
}
