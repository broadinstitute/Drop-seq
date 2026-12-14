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

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.zip.GZIPInputStream;

import org.testng.Assert;
import org.testng.SkipException;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.util.CloseableIterator;
import htsjdk.tribble.index.IndexFactory;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.variantcontext.writer.Options;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder;
import htsjdk.variant.vcf.VCFCodec;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.vcf.VCFFormatHeaderLine;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFHeaderLine;
import htsjdk.variant.vcf.VCFHeaderLineCount;
import htsjdk.variant.vcf.VCFHeaderLineType;
import htsjdk.variant.vcf.VCFInfoHeaderLine;
import htsjdk.variant.vcf.VCFStandardHeaderLines;

public class ParallelVariantContextWriterTest {
    private static final List<String> SAMPLES = Arrays.asList("s1", "s2", "s3");
    private static final Allele REF = Allele.create("A", true);
    private static final Allele ALT = Allele.create("G", false);

    private static VCFHeader makeHeader() {
        final Set<VCFHeaderLine> lines = new HashSet<>();
        VCFStandardHeaderLines.addStandardFormatLines(lines, false, "GT", "GQ");
        lines.add(new VCFInfoHeaderLine("AF", VCFHeaderLineCount.A, VCFHeaderLineType.Float, "allele frequency"));
        lines.add(new VCFFormatHeaderLine("DP", 1, VCFHeaderLineType.Integer, "depth"));
        final VCFHeader header = new VCFHeader(lines, SAMPLES);
        final SAMSequenceDictionary dict = new SAMSequenceDictionary();
        dict.addSequence(new SAMSequenceRecord("chr1", 100000));
        dict.addSequence(new SAMSequenceRecord("chr2", 100000));
        header.setSequenceDictionary(dict);
        return header;
    }

    // Records on two contigs, with varied INFO and genotype fields.
    private static List<VariantContext> makeRecords(final int perContig) {
        final List<VariantContext> result = new ArrayList<>();
        for (final String contig : Arrays.asList("chr1", "chr2")) {
            for (int i = 1; i <= perContig; i++) {
                final int pos = i * 7;
                final List<Genotype> genotypes = new ArrayList<>();
                for (int s = 0; s < SAMPLES.size(); s++) {
                    final GenotypeBuilder gb = new GenotypeBuilder(SAMPLES.get(s), (i + s) % 3 == 0
                            ? Arrays.asList(REF, REF) : (i + s) % 3 == 1 ? Arrays.asList(REF, ALT) : Arrays.asList(ALT, ALT));
                    if ((i + s) % 5 != 0)
                        gb.GQ(10 + (i + s) % 80).DP(i + s);
                    genotypes.add(gb.make());
                }
                result.add(new VariantContextBuilder("test", contig, pos, pos, Arrays.asList(REF, ALT))
                        .id(i % 4 == 0 ? "rs" + i : ".").attribute("AF", 0.1 * (i % 10)).genotypes(genotypes).make());
            }
        }
        return result;
    }

    private static File writeWithHtsjdk(final VCFHeader header, final List<VariantContext> records) throws IOException {
        final File file = File.createTempFile("htsjdk.", ".vcf.gz");
        file.deleteOnExit();
        new File(file.getPath() + ".tbi").deleteOnExit();
        try (VariantContextWriter writer = new VariantContextWriterBuilder().setOutputFile(file)
                .setReferenceDictionary(header.getSequenceDictionary()).setOption(Options.INDEX_ON_THE_FLY).build()) {
            writer.writeHeader(header);
            records.forEach(writer::add);
        }
        return file;
    }

    private static File writeWithParallelWriter(final VCFHeader header, final List<VariantContext> records,
            final int encodeThreads, final int compressThreads, final int batchRecords) throws IOException {
        final File file = File.createTempFile("parallel.", ".vcf.gz");
        file.deleteOnExit();
        new File(file.getPath() + ".tbi").deleteOnExit();
        try (ParallelVariantContextWriter writer = new ParallelVariantContextWriter(file.toPath(), encodeThreads, compressThreads, batchRecords)) {
            writer.writeHeader(header);
            records.forEach(writer::add);
        }
        return file;
    }

    private static String decompress(final File file) throws IOException {
        try (GZIPInputStream in = new GZIPInputStream(Files.newInputStream(file.toPath()))) {
            return new String(in.readAllBytes(), StandardCharsets.UTF_8);
        }
    }

    @DataProvider(name = "threads")
    public Object[][] threads() {
        // encode threads, compress threads, records per batch
        return new Object[][]{{1, 1, 100}, {3, 2, 7}, {4, 1, 1}, {2, 3, 1000}};
    }

    @Test(dataProvider = "threads")
    public void testSameTextAsHtsjdkWriter(final int encodeThreads, final int compressThreads, final int batchRecords) throws IOException {
        final VCFHeader header = makeHeader();
        // many more records than fit in the queue of encoded batches
        final List<VariantContext> records = makeRecords(500);
        final File expected = writeWithHtsjdk(header, records);
        final File actual = writeWithParallelWriter(header, records, encodeThreads, compressThreads, batchRecords);
        Assert.assertEquals(decompress(actual), decompress(expected));
    }

    @Test
    public void testIndexAnswersRegionQueries() throws IOException {
        final VCFHeader header = makeHeader();
        final List<VariantContext> records = makeRecords(500);
        final File expected = writeWithHtsjdk(header, records);
        final File actual = writeWithParallelWriter(header, records, 3, 2, 7);
        Assert.assertTrue(new File(actual.getPath() + ".tbi").exists());
        try (VCFFileReader e = new VCFFileReader(expected, true); VCFFileReader a = new VCFFileReader(actual, true)) {
            for (final String[] region : new String[][]{{"chr1", "1", "50"}, {"chr1", "1000", "2000"}, {"chr2", "70", "3500"}, {"chr2", "3490", "3500"}, {"chr1", "99999", "100000"}}) {
                Assert.assertEquals(positions(a.query(region[0], Integer.parseInt(region[1]), Integer.parseInt(region[2]))),
                        positions(e.query(region[0], Integer.parseInt(region[1]), Integer.parseInt(region[2]))), String.join(":", region));
            }
            Assert.assertFalse(positions(a.query("chr2", 70, 3500)).isEmpty());
        }
    }

    // The index is built without parsing the genotypes; it must be the index htsjdk's own codec makes.
    @Test
    public void testIndexIsTheSameAsHtsjdkCodecIndex() throws IOException {
        final File actual = writeWithParallelWriter(makeHeader(), makeRecords(500), 3, 2, 7);
        final File standard = File.createTempFile("standard.", ".tbi");
        standard.deleteOnExit();
        IndexFactory.createIndex(actual, new VCFCodec(), IndexFactory.IndexType.TABIX).write(standard);
        Assert.assertEquals(decompress(new File(actual.getPath() + ".tbi")), decompress(standard));
    }

    private static List<String> positions(final CloseableIterator<VariantContext> iter) {
        final List<String> result = new ArrayList<>();
        iter.forEachRemaining(vc -> result.add(vc.getContig() + ":" + vc.getStart()));
        iter.close();
        return result;
    }

    @Test
    public void testNoRecords() throws IOException {
        final VCFHeader header = makeHeader();
        final File actual = writeWithParallelWriter(header, new ArrayList<>(), 2, 2, 10);
        Assert.assertEquals(decompress(actual), decompress(writeWithHtsjdk(header, new ArrayList<>())));
    }

    @Test
    public void testReadByCommandLineTools() throws IOException, InterruptedException {
        final File actual = writeWithParallelWriter(makeHeader(), makeRecords(500), 3, 2, 7);
        if (!commandExists("bcftools") || !commandExists("tabix") || !commandExists("bgzip"))
            throw new SkipException("bcftools, tabix and bgzip are needed for this test");
        // bgzip -t checks the BGZF blocks, including the end-of-file block
        Assert.assertEquals(run("bgzip", "-t", actual.getPath()).exit(), 0);
        final Result count = run("bcftools", "view", "-H", actual.getPath());
        Assert.assertEquals(count.exit(), 0);
        Assert.assertEquals(count.output().lines().count(), 1000L);
        final Result region = run("tabix", actual.getPath(), "chr2:70-3500");
        Assert.assertEquals(region.exit(), 0);
        Assert.assertEquals(region.output().lines().count(), 3500L / 7 - 9);
        Assert.assertEquals(run("bcftools", "index", "-n", actual.getPath() + ".tbi").exit(), 0);
    }

    @Test(expectedExceptions = IllegalStateException.class)
    public void testRecordBeforeHeader() throws IOException {
        final File file = File.createTempFile("parallel.", ".vcf.gz");
        file.deleteOnExit();
        final ParallelVariantContextWriter writer = new ParallelVariantContextWriter(file.toPath(), 2, 1);
        writer.add(makeRecords(1).get(0));
    }

    @Test(expectedExceptions = IllegalArgumentException.class)
    public void testRejectsOutputThatIsNotVcfGz() throws IOException {
        new ParallelVariantContextWriter(new File("out.vcf").toPath(), 1, 1);
    }

    // A record with an INFO field the header does not define fails in an encoding thread; the failure must not hang the writer.
    @Test
    public void testEncodingFailureIsRethrown() throws IOException {
        final VCFHeader header = makeHeader();
        final List<VariantContext> records = makeRecords(500);
        records.set(250, new VariantContextBuilder(records.get(250)).attribute("NOT_IN_HEADER", 1).make());
        boolean failed = false;
        try {
            writeWithParallelWriter(header, records, 3, 2, 7);
        } catch (final RuntimeException e) {
            failed = true;
        }
        Assert.assertTrue(failed);
    }

    // With more than one thread, .vcf.gz gets the parallel writer; 1 thread, BCF and plain VCF get htsjdk's writer.
    @DataProvider(name = "writerChoice")
    public Object[][] writerChoice() {
        return new Object[][]{{".vcf.gz", 4, true}, {".vcf.gz", 1, false}, {".bcf", 4, false}, {".vcf", 4, false}};
    }

    @Test(dataProvider = "writerChoice")
    public void testCreateChoosesWriterByFormatAndThreads(final String extension, final int numThreads, final boolean parallel) throws IOException {
        final VCFHeader header = makeHeader();
        final File file = File.createTempFile("choice.", extension);
        file.deleteOnExit();
        new File(file.getPath() + ".tbi").deleteOnExit();
        new File(file.getPath() + ".idx").deleteOnExit();
        final List<VariantContext> records = makeRecords(100);
        try (VariantContextWriter writer = ParallelVariantContextWriter.create(file, header.getSequenceDictionary(), numThreads)) {
            Assert.assertEquals(writer instanceof ParallelVariantContextWriter, parallel);
            writer.writeHeader(header);
            records.forEach(writer::add);
        }
        // whichever writer was used, the file reads back with all its records
        try (VCFFileReader reader = new VCFFileReader(file, false)) {
            int count = 0;
            for (final VariantContext vc : reader)
                count++;
            Assert.assertEquals(count, records.size());
        }
        Assert.assertNull(ParallelVariantContextWriter.create(null, header.getSequenceDictionary(), numThreads));
    }

    private record Result(int exit, String output) { }

    private static boolean commandExists(final String command) {
        try {
            return new ProcessBuilder("which", command).start().waitFor() == 0;
        } catch (final IOException | InterruptedException e) {
            return false;
        }
    }

    private static Result run(final String... command) throws IOException, InterruptedException {
        final Process process = new ProcessBuilder(command).redirectErrorStream(true).start();
        final String output = new String(process.getInputStream().readAllBytes(), StandardCharsets.UTF_8);
        return new Result(process.waitFor(), output);
    }
}
