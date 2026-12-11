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
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Iterator;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;

import org.broadinstitute.dropseqrna.vcftools.filters.MonomorphicVariantContextFilter;
import org.testng.Assert;
import org.testng.annotations.BeforeClass;
import org.testng.annotations.Test;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.variantcontext.writer.Options;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.vcf.VCFFormatHeaderLine;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFHeaderLine;
import htsjdk.variant.vcf.VCFHeaderLineType;
import htsjdk.variant.vcf.VCFHeaderLineCount;
import htsjdk.variant.vcf.VCFStandardHeaderLines;
import htsjdk.samtools.util.Log;
import picard.annotation.LocusFunction;

/**
 * The fixture has five donors, d1-d5, and one gene (CDS 120-180 and 320-380 inside exons 100-200 and 300-400) on contigs 1 and X.
 * Each record's position says what it tests; see {@link #records}.
 */
public class PrefilterVcfTest {

	private static final List<String> DONORS = Arrays.asList("d1", "d2", "d3", "d4", "d5");
	private static final List<String> RICH_DONOR_ORDER = Arrays.asList("d4", "d2", "d5", "d1", "d3");
	private static final String GOOD = "0/1:50";

	private File dir;
	private File gtf;
	private File vcf;
	private File vcfNoGq;

	@BeforeClass
	public void setup() throws IOException {
		dir = Files.createTempDirectory("PrefilterVcfTest").toFile();
		dir.deleteOnExit();
		gtf = writeGtf("1");
		vcf = new File(dir, "in.vcf");
		writeVcf(vcf, true);
		vcfNoGq = new File(dir, "in_nogq.vcf");
		writeVcf(vcfNoGq, false);
	}

	private File writeGtf(final String contigs) throws IOException {
		final List<String> lines = new ArrayList<>();
		for (final String c : contigs.split(",")) {
			// distinct gene and transcript ids per contig: a gene name on several contigs is skipped by the loader.
			final String attr = "gene_id \"G" + c + "\"; transcript_id \"T" + c + "\"; gene_name \"G" + c + "\"; gene_biotype \"protein_coding\"; transcript_name \"T" + c + "\";";
			lines.add(String.join("\t", c, "test", "exon", "100", "200", ".", "+", ".", attr));
			lines.add(String.join("\t", c, "test", "exon", "300", "400", ".", "+", ".", attr));
			lines.add(String.join("\t", c, "test", "CDS", "120", "180", ".", "+", "0", attr));
			lines.add(String.join("\t", c, "test", "CDS", "320", "380", ".", "+", "0", attr));
		}
		final File f = new File(dir, "test_" + contigs.replace(",", "_") + ".gtf");
		Files.write(f.toPath(), lines);
		return f;
	}

	private static Genotype gt(final String sample, final String spec, final Allele ref, final Allele alt, final Allele alt2) {
		final String[] x = spec.split(":");
		final List<Allele> alleles = new ArrayList<>();
		for (final String a : x[0].split("/")) {
			switch (a) {
			case "0": alleles.add(ref); break;
			case "1": alleles.add(alt); break;
			case "2": alleles.add(alt2); break;
			default: alleles.add(Allele.NO_CALL);
			}
		}
		return new GenotypeBuilder(sample, alleles).GQ(Integer.parseInt(x[1])).make();
	}

	private static VariantContext rec(final String contig, final int pos, final String ref, final String alt, final boolean lowQual,
			final String... specs) {
		final Allele r = Allele.create(ref, true);
		final Allele a = Allele.create(alt.substring(0, 1));
		final List<Allele> alleles = new ArrayList<>(Arrays.asList(r, a));
		Allele a2 = null;
		if (alt.length() > 1) {
			a2 = Allele.create(alt.substring(1, 2));
			alleles.add(a2);
		}
		final List<Genotype> gts = new ArrayList<>();
		for (int i = 0; i < specs.length; i++)
			gts.add(gt(DONORS.get(i), specs[i], r, a, a2));
		final VariantContextBuilder b = new VariantContextBuilder("test", contig, pos, pos, alleles).genotypes(gts);
		if (lowQual)
			b.filter("LowQual");
		else
			b.passFilters();
		return b.make();
	}

	private static String[] all(final String spec) {
		final String[] s = new String[5];
		Arrays.fill(s, spec);
		return s;
	}

	/** The fixture's records, in file order. Position 1:N unless noted. */
	private static List<VariantContext> records() {
		final String low = ":0";
		final List<VariantContext> r = new ArrayList<>();
		r.add(rec("1", 50, "A", "G", false, all(GOOD)));       // outside the gene
		r.add(rec("1", 110, "A", "G", false, all(GOOD)));      // UTR
		r.add(rec("1", 121, "A", "G", true, all(GOOD)));       // FILTER=LowQual
		r.add(rec("1", 122, "A", "GT", false, all(GOOD)));     // 3 alleles
		r.add(rec("1", 123, "A", "G", false, all("0/0:50")));  // all hom-ref: monomorphic
		r.add(rec("1", 124, "A", "G", false, all("1/1:50")));  // all hom-var: monomorphic
		r.add(rec("1", 125, "A", "G", false, all("./.:0")));   // no calls
		r.add(rec("1", 126, "A", "G", false, all("0/1" + low))); // low call rate everywhere
		r.add(rec("1", 127, "A", "G", false, GOOD, "0/0:50", "0/1" + low, "0/1" + low, "0/1" + low));   // passes only for S = {d1, d2}
		r.add(rec("1", 128, "A", "G", false, "0/0:50", "0/0:50", "0/1" + low, "0/1" + low, "0/1" + low)); // S monomorphic, ALL fails call rate
		r.add(rec("1", 129, "A", "G", false, GOOD, GOOD, GOOD, "0/1" + low, "0/1" + low));              // passes ALL call rate (3/5)
		r.add(rec("1", 130, "A", "T", false, all(GOOD)));      // A/T: only dropped when there is no GQ
		r.add(rec("1", 150, "A", "G", false, all(GOOD)));      // CODING
		r.add(rec("1", 250, "A", "G", false, all(GOOD)));      // INTRONIC
		r.add(rec("X", 150, "A", "G", false, all(GOOD)));      // CODING on an ignored contig
		return r;
	}

	private VCFHeader header(final boolean withGq) {
		final Set<VCFHeaderLine> lines = new LinkedHashSet<>();
		VCFStandardHeaderLines.addStandardFormatLines(lines, false, "GT");
		if (withGq)
			lines.add(new VCFFormatHeaderLine("GQ", 1, VCFHeaderLineType.Integer, "Genotype Quality"));
		lines.add(new htsjdk.variant.vcf.VCFFilterHeaderLine("LowQual", "Low quality"));
		final VCFHeader h = new VCFHeader(lines, DONORS);
		final SAMSequenceDictionary dict = new SAMSequenceDictionary();
		dict.addSequence(new SAMSequenceRecord("1", 1000));
		dict.addSequence(new SAMSequenceRecord("X", 1000));
		h.setSequenceDictionary(dict);
		return h;
	}

	private void writeVcf(final File out, final boolean withGq) {
		final VCFHeader h = header(withGq);
		final VariantContextWriterBuilder b = new VariantContextWriterBuilder().setOutputFile(out)
				.setReferenceDictionary(h.getSequenceDictionary()).setOption(Options.INDEX_ON_THE_FLY);
		try (VariantContextWriter w = b.build()) {
			w.writeHeader(h);
			for (final VariantContext vc : records()) {
				if (!withGq) // the fixture has no GQ values without the header line
					w.add(new VariantContextBuilder(vc).genotypes(stripGq(vc)).make());
				else
					w.add(vc);
			}
		}
	}

	private static List<Genotype> stripGq(final VariantContext vc) {
		final List<Genotype> result = new ArrayList<>();
		for (final Genotype g : vc.getGenotypes())
			result.add(new GenotypeBuilder(g).noGQ().make());
		return result;
	}

	private PrefilterVcf clp(final File in, final String outName) {
		final PrefilterVcf p = new PrefilterVcf();
		p.VCF = in;
		p.OUTPUT = new File(dir, outName);
		p.ANNOTATIONS_FILE = gtf;
		p.IGNORED_CHROMOSOMES = new ArrayList<>(Collections.singletonList("X"));
		return p;
	}

	private File sampleFile(final String name, final String... donors) throws IOException {
		final File f = new File(dir, name);
		Files.write(f.toPath(), Arrays.asList(donors));
		return f;
	}

	private List<String> run(final PrefilterVcf p) {
		Assert.assertEquals(p.doWork(), 0);
		final List<String> kept = new ArrayList<>();
		// ACTS opens the output with an index, so the index must exist.
		try (VCFFileReader r = new VCFFileReader(p.OUTPUT, true)) {
			for (final VariantContext vc : r)
				kept.add(vc.getContig() + ":" + vc.getStart());
		}
		return kept;
	}

	private static List<String> positions(final String contig, final int... pos) {
		final List<String> l = new ArrayList<>();
		for (final int i : pos)
			l.add(contig + ":" + i);
		return l;
	}

	/** Rules 1, 3, 5 and 6 with the default locus functions and no SAMPLE_FILE. */
	@Test
	public void testDefaults() {
		final List<String> kept = run(clp(vcf, "defaults.vcf.gz"));
		Assert.assertEquals(kept, positions("1", 110, 129, 130, 150));
	}

	@Test
	public void testSampleFile() throws IOException {
		final PrefilterVcf p = clp(vcf, "sample.vcf.gz");
		p.SAMPLE_FILE.add(sampleFile("s12.txt", "d1", "d2"));
		// 127 passes the call rate and polymorphism for {d1,d2}; 128 is monomorphic for {d1,d2}.
		Assert.assertEquals(run(p), positions("1", 110, 127, 129, 130, 150));
	}

	@Test
	public void testSampleFileEqualToAllDonorsAppliesNoMonomorphicFilter() throws IOException {
		final PrefilterVcf p = clp(vcf, "sampleall.vcf.gz");
		p.SAMPLE_FILE.add(sampleFile("sall.txt", "d1", "d2", "d3", "d4", "d5"));
		Assert.assertEquals(run(p), positions("1", 110, 129, 130, 150));
	}

	@Test
	public void testTwoSampleFiles() throws IOException {
		final PrefilterVcf p = clp(vcf, "twosamples.vcf.gz");
		p.SAMPLE_FILE.add(sampleFile("s12b.txt", "d1", "d2"));
		p.SAMPLE_FILE.add(sampleFile("s45.txt", "d4", "d5"));
		// d4,d5 have GQ 0 everywhere (call rate fails); the result is that of {d1,d2}.
		Assert.assertEquals(run(p), positions("1", 110, 127, 129, 130, 150));
	}

	@Test
	public void testLocusFunctions() {
		PrefilterVcf p = clp(vcf, "intronic_added.vcf.gz");
		p.LOCUS_FUNCTION_LIST = new ArrayList<>(Arrays.asList(LocusFunction.CODING, LocusFunction.UTR, LocusFunction.INTRONIC));
		Assert.assertEquals(run(p), positions("1", 110, 129, 130, 150, 250));

		p = clp(vcf, "intronic_only.vcf.gz");
		p.LOCUS_FUNCTION_LIST = new ArrayList<>(Collections.singletonList(LocusFunction.INTRONIC));
		Assert.assertEquals(run(p), positions("1", 250));

		// INTERGENIC turns the rule off.
		p = clp(vcf, "intergenic.vcf.gz");
		p.LOCUS_FUNCTION_LIST = new ArrayList<>(Arrays.asList(LocusFunction.CODING, LocusFunction.INTERGENIC));
		Assert.assertEquals(run(p), positions("1", 50, 110, 129, 130, 150, 250));
	}

	@Test
	public void testIgnoredChromosomesEmptyKeepsX() throws IOException {
		final PrefilterVcf p = clp(vcf, "keepx.vcf.gz");
		p.IGNORED_CHROMOSOMES = new ArrayList<>();
		p.ANNOTATIONS_FILE = writeGtf("1,X");
		final List<String> kept = run(p);
		Assert.assertTrue(kept.contains("X:150"));
	}

	/** Without GQ in the header the GQ threshold is disabled and A/T SNPs are dropped. */
	/** Without the call rate rule the output depends on no donor list, and the real filter chain still passes the same sites on it. */
	@Test
	public void testNoCallRateFilter() throws IOException {
		final PrefilterVcf p = clp(vcf, "nocallrate.vcf.gz");
		p.APPLY_CALL_RATE_FILTER = false;
		final List<String> kept = run(p);
		// the sites that only failed the call rate (126, 127, 128) are now kept; 125 (no calls) is still monomorphic.
		Assert.assertEquals(kept, positions("1", 110, 126, 127, 128, 129, 130, 150));
		Assert.assertEquals(p.rejectedCallRate, 0);
		// a SAMPLE_FILE changes nothing when the rule is off
		final PrefilterVcf q = clp(vcf, "nocallrate_s.vcf.gz");
		q.APPLY_CALL_RATE_FILTER = false;
		q.SAMPLE_FILE.add(sampleFile("s12d.txt", "d1", "d2"));
		Assert.assertEquals(run(q), kept);
		// the real chain (which applies the call rate) passes the same sites on the call-rate-free file as on the default output.
		final PrefilterVcf def = clp(vcf, "nocallrate_default.vcf.gz");
		run(def);
		Assert.assertEquals(chainSites(p.OUTPUT), chainSites(def.OUTPUT));
		Assert.assertEquals(chainSites(p.OUTPUT), positions("1", 110, 129, 130, 150));
	}

	@Test
	public void testNoGq() {
		final List<String> kept = run(clp(vcfNoGq, "nogq.vcf.gz"));
		// every genotype counts as called without GQ, so only the A/T site and the monomorphic and no-call sites go.
		Assert.assertEquals(kept, positions("1", 110, 126, 127, 128, 129, 150));
	}

	/** The kept records must be exactly what the real GDAC / ACTS filter chains pass, minus the sites monomorphic across all donors. */
	@Test
	public void testDifferentialAgainstRealFilterChains() throws IOException {
		final PrefilterVcf p = clp(vcf, "diff.vcf.gz");
		p.LOCUS_FUNCTION_LIST = new ArrayList<>(Arrays.asList(LocusFunction.CODING, LocusFunction.INTERGENIC)); // rule 2 off
		final File s12 = sampleFile("s12c.txt", "d1", "d2");
		p.SAMPLE_FILE.add(s12);
		final List<String> kept = run(p);

		final Set<String> expected = new LinkedHashSet<>();
		final MonomorphicVariantContextFilter allMonomorphic = new MonomorphicVariantContextFilter(Collections.emptyIterator(), DONORS);
		try (VCFFileReader reader = new VCFFileReader(vcf, false)) {
			final List<List<String>> chains = Arrays.asList(Collections.<String>emptyList(), Arrays.asList("d1", "d2"));
			for (final List<String> samples : chains) {
				final Iterator<VariantContext> it = SampleAssignmentVCFUtils.getVCFIterator(reader, samples, false, 30, 0.5,
						Collections.singletonList("X"), Log.getInstance(PrefilterVcfTest.class));
				while (it.hasNext()) {
					final VariantContext vc = it.next();
					if (!allMonomorphic.filterOut(vc))
						expected.add(vc.getContig() + ":" + vc.getStart());
				}
			}
		}
		final List<String> sorted = new ArrayList<>(expected);
		sorted.sort((a, b) -> Integer.compare(Integer.parseInt(a.split(":")[1]), Integer.parseInt(b.split(":")[1])));
		Assert.assertEquals(kept, sorted);
	}

	@Test
	public void testThreadsGiveIdenticalRecords() {
		final PrefilterVcf one = clp(vcf, "t1.vcf.gz");
		final PrefilterVcf four = clp(vcf, "t4.vcf.gz");
		four.NUM_THREADS = 4;
		Assert.assertEquals(run(four), run(one));
	}

	@Test
	public void testBcfRoundTrips() throws IOException {
		final File bcf = new File(dir, "in.bcf");
		writeVcf(bcf, true);
		// BCF in, BCF out
		PrefilterVcf p = clp(bcf, "out.bcf");
		final List<String> fromBcf = run(p);
		Assert.assertEquals(fromBcf, positions("1", 110, 129, 130, 150));
		Assert.assertTrue(new File(dir, "out.bcf.idx").exists());
		// VCF in, BCF out; BCF in, VCF.gz out
		Assert.assertEquals(run(clp(vcf, "out2.bcf")), fromBcf);
		Assert.assertEquals(run(clp(bcf, "out3.vcf.gz")), fromBcf);
	}

	@Test
	public void testReport() throws IOException {
		final PrefilterVcf p = clp(vcf, "report.vcf.gz");
		p.REPORT = new File(dir, "report.txt");
		run(p);
		final List<String> lines = Files.readAllLines(p.REPORT.toPath());
		Assert.assertEquals(lines.size(), 10);
		Assert.assertTrue(lines.get(2).trim().startsWith("chromosome"));
		Assert.assertTrue(lines.get(8).trim().startsWith("kept"));
		Assert.assertTrue(lines.get(9).trim().startsWith("read"));
		Assert.assertEquals(p.recordsRead, records().size());
		Assert.assertEquals(p.recordsKept, 4);
	}

	/** The input header is copied unchanged: no added lines. */
	@Test
	public void testHeaderUnchanged() {
		final PrefilterVcf p = clp(vcf, "header.vcf.gz");
		run(p);
		try (VCFFileReader in = new VCFFileReader(vcf, false); VCFFileReader out = new VCFFileReader(p.OUTPUT, true)) {
			Assert.assertEquals(out.getFileHeader().getMetaDataInInputOrder(), in.getFileHeader().getMetaDataInInputOrder());
			Assert.assertEquals(out.getFileHeader().getSampleNamesInOrder(), DONORS);
		}
	}

	@Test(expectedExceptions = IllegalArgumentException.class)
	public void testAnnotationWithoutVcfContigsFails() throws IOException {
		final PrefilterVcf p = clp(vcf, "nogenes.vcf.gz");
		p.ANNOTATIONS_FILE = writeGtf("chr1");
		p.doWork();
	}

	/** A copy of the fixture with an ID, QUAL, INFO, and genotype AD and PS, which slimming must remove. */
	private File writeRichVcf(final boolean withGq) {
		final File out = new File(dir, withGq ? "rich.vcf" : "rich_nogq.vcf");
		final VCFHeader base = header(withGq);
		final Set<VCFHeaderLine> lines = new LinkedHashSet<>(base.getMetaDataInInputOrder());
		lines.add(new htsjdk.variant.vcf.VCFInfoHeaderLine("DP", 1, VCFHeaderLineType.Integer, "Depth"));
		lines.add(new VCFFormatHeaderLine("AD", VCFHeaderLineCount.R, VCFHeaderLineType.Integer, "Allelic depths"));
		lines.add(new VCFFormatHeaderLine("PS", 1, VCFHeaderLineType.Integer, "Phasing set"));
		final VCFHeader h = new VCFHeader(lines, RICH_DONOR_ORDER); // not sorted by name, to check that the column order survives
		h.setSequenceDictionary(base.getSequenceDictionary());
		final VariantContextWriterBuilder b = new VariantContextWriterBuilder().setOutputFile(out)
				.setReferenceDictionary(h.getSequenceDictionary()).setOption(Options.INDEX_ON_THE_FLY);
		try (VariantContextWriter w = b.build()) {
			w.writeHeader(h);
			for (final VariantContext vc : records()) {
				final List<Genotype> gts = new ArrayList<>();
				for (final Genotype g : vc.getGenotypes()) {
					final GenotypeBuilder gb = new GenotypeBuilder(g).AD(new int[] { 7, 9 }).attribute("PS", 5);
					if (!withGq)
						gb.noGQ();
					gts.add(gb.make());
				}
				w.add(new VariantContextBuilder(vc).id("rs" + vc.getStart()).log10PError(-3.0).attribute("DP", 100).genotypes(gts).make());
			}
		}
		return out;
	}

	/** Slimming keeps the same records, IDs, alleles, genotype types and GQs, and drops everything else the downstream programs ignore. */
	@Test
	public void testSlimRecords() throws IOException {
		final File rich = writeRichVcf(true);
		final PrefilterVcf full = clp(rich, "full.vcf.gz");
		final PrefilterVcf slim = clp(rich, "slim.vcf.gz");
		slim.SLIM_RECORDS = true;
		Assert.assertEquals(run(slim), run(full));
		Assert.assertEquals(run(slim), positions("1", 110, 129, 130, 150));

		try (VCFFileReader f = new VCFFileReader(full.OUTPUT, true); VCFFileReader s = new VCFFileReader(slim.OUTPUT, true)) {
			// the full output still has the extra fields, so the comparison below is meaningful
			final VariantContext fullFirst = f.iterator().next();
			Assert.assertTrue(fullFirst.hasAttribute("DP"));
			Assert.assertTrue(fullFirst.getGenotype("d1").hasAD());

			final Iterator<VariantContext> fi = f.iterator();
			for (final VariantContext sv : s) {
				final VariantContext fv = fi.next();
				Assert.assertEquals(sv.getID(), fv.getID());
				Assert.assertEquals(sv.getAlleles(), fv.getAlleles());
				Assert.assertTrue(sv.getAttributes().isEmpty());
				Assert.assertFalse(sv.hasLog10PError());
				Assert.assertFalse(sv.isFiltered());
				for (final Genotype g : fv.getGenotypes()) {
					final Genotype sg = sv.getGenotype(g.getSampleName());
					Assert.assertEquals(sg.getType(), g.getType());
					Assert.assertEquals(sg.getGQ(), g.getGQ());
					Assert.assertFalse(sg.hasAD());
					Assert.assertTrue(sg.getExtendedAttributes().isEmpty());
				}
			}
			final VCFHeader sh = s.getFileHeader();
			Assert.assertTrue(sh.getInfoHeaderLines().isEmpty());
			Assert.assertEquals(sh.getFormatHeaderLines().size(), 2);
			Assert.assertNotNull(sh.getFormatHeaderLine("GT"));
			Assert.assertNotNull(sh.getFormatHeaderLine("GQ"));
			Assert.assertEquals(sh.getGenotypeSamples(), RICH_DONOR_ORDER);
			Assert.assertEquals(f.getFileHeader().getGenotypeSamples(), RICH_DONOR_ORDER);
			Assert.assertEquals(sh.getSequenceDictionary().size(), 2);
		}

		// the real GDAC / ACTS filter chain passes the same sites on the slim output as on the full output
		Assert.assertEquals(chainSites(slim.OUTPUT), chainSites(full.OUTPUT));
		Assert.assertEquals(chainSites(slim.OUTPUT).size(), 4);
	}

	/** Without a GQ header line, slimming adds none, so downstream still disables the GQ threshold. */
	@Test
	public void testSlimRecordsNoGq() throws IOException {
		final PrefilterVcf slim = clp(writeRichVcf(false), "slim_nogq.vcf.gz");
		slim.SLIM_RECORDS = true;
		run(slim);
		try (VCFFileReader s = new VCFFileReader(slim.OUTPUT, true)) {
			Assert.assertNull(s.getFileHeader().getFormatHeaderLine("GQ"));
			for (final VariantContext vc : s)
				for (final Genotype g : vc.getGenotypes())
					Assert.assertFalse(g.hasGQ());
		}
	}

	private List<String> chainSites(final File f) {
		final List<String> sites = new ArrayList<>();
		try (VCFFileReader reader = new VCFFileReader(f, true)) {
			final Iterator<VariantContext> it = SampleAssignmentVCFUtils.getVCFIterator(reader, Collections.<String>emptyList(), false, 30, 0.5,
					Collections.singletonList("X"), Log.getInstance(PrefilterVcfTest.class));
			while (it.hasNext()) {
				final VariantContext vc = it.next();
				sites.add(vc.getContig() + ":" + vc.getStart());
			}
		}
		return sites;
	}
}
