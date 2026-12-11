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
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.dropseqrna.annotation.AnnotationUtils;
import org.broadinstitute.dropseqrna.annotation.GeneAnnotationReader;
import org.broadinstitute.dropseqrna.barnyard.GeneFunctionCommandLineBase;
import org.broadinstitute.dropseqrna.cmdline.CustomCommandLineValidationHelper;
import org.broadinstitute.dropseqrna.cmdline.DropSeq;
import org.broadinstitute.dropseqrna.vcftools.filters.CallRateVariantContextFilter;
import org.broadinstitute.dropseqrna.vcftools.filters.ChromosomeVariantFilter;
import org.broadinstitute.dropseqrna.vcftools.filters.FlipSNPFilter;
import org.broadinstitute.dropseqrna.vcftools.filters.MonomorphicVariantContextFilter;
import org.broadinstitute.dropseqrna.vcftools.filters.SimpleDiploidVariantContextFilter;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.Log;
import htsjdk.samtools.util.OverlapDetector;
import htsjdk.samtools.util.ProgressLogger;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.variantcontext.writer.Options;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.vcf.VCFFilterHeaderLine;
import htsjdk.variant.vcf.VCFFormatHeaderLine;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFHeaderLine;
import htsjdk.variant.vcf.VCFInfoHeaderLine;
import picard.annotation.Gene;
import picard.annotation.LocusFunction;
import picard.cmdline.CommandLineProgram;

@CommandLineProgramProperties(
        summary = "Reads a VCF/VCF.gz/uncompressed BCF once and writes only the records that GatherDigitalAlleleCounts and "
                + "AssignCellsToSamples could use, so that every per-slice run reads a much smaller file.  A record is kept if it "
                + "(1) is not on an ignored chromosome, (2) is at a position where a read could be counted: some gene has all of its "
                + "locus functions at that base in LOCUS_FUNCTION_LIST, (3) passes the diploid SNP quality filter, (4) passes the "
                + "A/T C/G strand-flip filter when the header has no GQ, (5) is not monomorphic across all donors, and "
                + "(6) unless APPLY_CALL_RATE_FILTER is false, has a sufficient genotype call rate across all donors (AssignCellsToSamples) or for at least one SAMPLE_FILE "
                + "(GatherDigitalAlleleCounts).  By default the header is copied unchanged and records are not modified; "
                + "SLIM_RECORDS writes only the fields the two programs read.  The parameters must "
                + "match the downstream runs; see the argument documentation.",
        oneLineSummary = "Filters a VCF to the records usable by GatherDigitalAlleleCounts and AssignCellsToSamples",
        programGroup = DropSeq.class)
public class PrefilterVcf extends CommandLineProgram {

	private static final Log log = Log.getInstance(PrefilterVcf.class);
	private static final int PROGRESS_INTERVAL = 1000000;

	@Argument(doc = "The input VCF, VCF.gz, or uncompressed BCF (as written by htsjdk; BGZF-compressed BCF is not supported).")
	public File VCF;

	@Argument(doc = "The output.  A .bcf or .vcf.gz file, chosen by extension.  An index is written next to it.")
	public File OUTPUT;

	@Argument(doc = "The GTF or refFlat annotation.  This must be the annotation TagReadWithGeneFunction used to tag the BAM.")
	public File ANNOTATIONS_FILE;

	@Argument(doc = "The donor file(s) GatherDigitalAlleleCounts will be run with.  This option can be specified multiple times.  "
			+ "A record is kept if it passes the GatherDigitalAlleleCounts filters for any of these files.", optional = true)
	public List<File> SAMPLE_FILE = new ArrayList<>();

	@Argument(doc = "The minimum genotype quality.  Must equal the downstream value.  Disabled (-1) when the VCF header has no GQ.")
	public Integer GQ_THRESHOLD = 30;

	@Argument(doc = "At least this fraction of donors must have a called genotype with GQ >= GQ_THRESHOLD.  Must equal the downstream value.")
	public double FRACTION_SAMPLES_PASSING = 0.5;

	@Argument(doc = "Contigs to drop.  Must be a subset of the IGNORED_CHROMOSOMES of every downstream run.", optional = true)
	public List<String> IGNORED_CHROMOSOMES = new ArrayList<>();

	@Argument(doc = "A list of locus functions that a read must be completely contained by to be counted.  Must equal the downstream value.  "
			+ "If INTERGENIC is included the locus function rule is turned off.")
	public List<LocusFunction> LOCUS_FUNCTION_LIST = new ArrayList<>(GeneFunctionCommandLineBase.DEFAULT_LOCUS_FUNCTION_LIST);

	@Argument(doc = "Optional file to write the table of how many records each rule rejected, the number kept, and the number read.  "
			+ "The same table is logged.", optional = true)
	public File REPORT;

	@Argument(doc = "Write each kept record with only the fields GatherDigitalAlleleCounts and AssignCellsToSamples read: "
			+ "CHROM, POS, ID, REF, ALT, FILTER=PASS, and per-donor GT and GQ.  QUAL, INFO and all other FORMAT fields are "
			+ "dropped, and the header keeps only the GT and GQ FORMAT lines.  The output is smaller and the downstream programs decode it faster.")
	public boolean SLIM_RECORDS = false;

	@Argument(doc = "Apply the genotype call rate rule (GQ_THRESHOLD and FRACTION_SAMPLES_PASSING).  Set to false, without SAMPLE_FILE, to make "
			+ "a VCF that does not depend on any donor list, so it can be reused for many experiments with the same IGNORED_CHROMOSOMES, "
			+ "LOCUS_FUNCTION_LIST and annotation.  GatherDigitalAlleleCounts and AssignCellsToSamples still apply their own call rate filter, "
			+ "so their output is unchanged; the file keeps a few percent more records.  GQ_THRESHOLD and FRACTION_SAMPLES_PASSING then have no effect, "
			+ "except that GQ_THRESHOLD of -1 (or a header without GQ) still turns on the strand-flip rule.")
	public boolean APPLY_CALL_RATE_FILTER = true;

	@Argument(doc = "The number of threads used to read and decode the input.")
	public int NUM_THREADS = 1;

	/** Counts of records, by the first rule that rejected them. */
	public long recordsRead, rejectedChromosome, rejectedLocusFunction, rejectedQuality, rejectedStrandFlip,
			rejectedMonomorphic, rejectedCallRate, recordsKept;

	public PrefilterVcf() {
		// The annotation must be loaded as TagReadWithGeneFunction loads it in the pipeline.
		this.VALIDATION_STRINGENCY = ValidationStringency.SILENT;
	}

	@Override
	protected String[] customCommandLineValidation() {
		final ArrayList<String> list = new ArrayList<>();
		IOUtil.assertFileIsReadable(VCF);
		IOUtil.assertFileIsReadable(ANNOTATIONS_FILE);
		IOUtil.assertFileIsWritable(OUTPUT);
		for (final File f : SAMPLE_FILE)
			IOUtil.assertFileIsReadable(f);
		if (REPORT != null)
			IOUtil.assertFileIsWritable(REPORT);
		final String name = OUTPUT.getName();
		if (!name.endsWith(".bcf") && !name.endsWith(".vcf.gz"))
			list.add("OUTPUT must end in .bcf or .vcf.gz: " + name);
		if (NUM_THREADS < 1)
			list.add("NUM_THREADS must be at least 1.");
		return CustomCommandLineValidationHelper.makeValue(super.customCommandLineValidation(), list);
	}

	@Override
	protected int doWork() {
		final VCFHeader header = readHeader();
		int gq = GQ_THRESHOLD;
		if (header.getFormatHeaderLine("GQ") == null) {
			gq = -1;
			log.info("Genotype Quality [GQ] not found in header.  Disabling GQ_THRESHOLD parameter");
		}
		final List<String> allDonors = header.getSampleNamesInOrder();

		// one list per SAMPLE_FILE, validated as GatherDigitalAlleleCounts does.
		final List<List<String>> donorSets = new ArrayList<>();
		for (final File f : SAMPLE_FILE)
			donorSets.add(SampleAssignmentVCFUtils.validateSampleNamesInVCF(header,
					SampleAssignmentVCFUtils.getVCFSamples(header, f), log));

		final OverlapDetector<Gene> genes = getGenes(header.getSequenceDictionary());
		filter(SLIM_RECORDS ? slimHeader(header) : header, gq, allDonors, donorSets, genes);
		return 0;
	}

	private VCFHeader readHeader() {
		try (final VCFFileReader reader = new VCFFileReader(VCF.toPath(), false)) {
			return reader.getFileHeader();
		}
	}

	/** Load the genes, or null if the locus function rule is off. */
	private OverlapDetector<Gene> getGenes(final SAMSequenceDictionary dict) {
		if (LOCUS_FUNCTION_LIST.contains(LocusFunction.INTERGENIC)) {
			log.warn("LOCUS_FUNCTION_LIST includes INTERGENIC: the locus function rule is turned off.");
			return null;
		}
		final OverlapDetector<Gene> genes = GeneAnnotationReader.loadAnnotationsFile(ANNOTATIONS_FILE, dict, VALIDATION_STRINGENCY);
		boolean any = false;
		for (final Gene g : genes.getAll())
			if (dict.getSequence(g.getContig()) != null) {
				any = true;
				break;
			}
		if (!any)
			throw new IllegalArgumentException("The annotation has no genes on the contigs of the VCF (for example chr1 vs 1): "
					+ "every record would be dropped.");
		return genes;
	}

	/**
	 * The header for slim records: the input's meta lines without the INFO lines, the FILTER lines other than PASS, and
	 * the FORMAT lines other than GT and GQ.  A GQ line is not added if the input has none, so the downstream programs
	 * still turn GQ_THRESHOLD off exactly as they would for the input.
	 */
	static VCFHeader slimHeader(final VCFHeader header) {
		final Set<VCFHeaderLine> lines = new LinkedHashSet<>();
		for (final VCFHeaderLine line : header.getMetaDataInInputOrder()) {
			if (line instanceof VCFInfoHeaderLine)
				continue;
			if (line instanceof VCFFilterHeaderLine && !"PASS".equals(((VCFFilterHeaderLine) line).getID()))
				continue;
			if (line instanceof VCFFormatHeaderLine) {
				final String id = ((VCFFormatHeaderLine) line).getID();
				if (!"GT".equals(id) && !"GQ".equals(id))
					continue;
			}
			lines.add(line);
		}
		// getGenotypeSamples is the order of the genotype columns; getSampleNamesInOrder is sorted by name.
		final VCFHeader slim = new VCFHeader(lines, header.getGenotypeSamples());
		slim.setSequenceDictionary(header.getSequenceDictionary());
		return slim;
	}

	/** The record with only CHROM, POS, ID, REF, ALT, FILTER=PASS and each genotype's alleles, phasing and GQ. */
	static VariantContext slim(final VariantContext vc) {
		final List<Genotype> genotypes = new ArrayList<>(vc.getNSamples());
		for (final Genotype g : vc.getGenotypes()) {
			final GenotypeBuilder gb = new GenotypeBuilder(g.getSampleName(), g.getAlleles()).phased(g.isPhased());
			if (g.hasGQ())
				gb.GQ(g.getGQ());
			genotypes.add(gb.make());
		}
		return new VariantContextBuilder(vc).log10PError(VariantContext.NO_LOG10_PERROR).passFilters()
				.attributes(Collections.emptyMap()).genotypes(genotypes).make();
	}

	private void filter(final VCFHeader header, final int gq, final List<String> allDonors, final List<List<String>> donorSets,
			final OverlapDetector<Gene> genes) {
		// The filters' filterOut methods are the same code GatherDigitalAlleleCounts and AssignCellsToSamples run.
		final java.util.Iterator<VariantContext> none = Collections.emptyIterator();
		final ChromosomeVariantFilter chromosomeFilter = new ChromosomeVariantFilter(none, IGNORED_CHROMOSOMES);
		final SimpleDiploidVariantContextFilter qualityFilter = new SimpleDiploidVariantContextFilter(none, true, true, 2);
		final FlipSNPFilter flipFilter = gq == -1 ? new FlipSNPFilter(none) : null;
		final MonomorphicVariantContextFilter allDonorsMonomorphic = new MonomorphicVariantContextFilter(none, allDonors);
		final CallRateVariantContextFilter allDonorsCallRate = new CallRateVariantContextFilter(none, gq, FRACTION_SAMPLES_PASSING);

		// GatherDigitalAlleleCounts level, one per SAMPLE_FILE.  GatherDigitalAlleleCounts runs the monomorphic filter whenever there is more than one donor.
		final List<CallRateVariantContextFilter> setCallRate = new ArrayList<>();
		final List<MonomorphicVariantContextFilter> setMonomorphic = new ArrayList<>();
		for (final List<String> s : donorSets) {
			setCallRate.add(new CallRateVariantContextFilter(none, gq, FRACTION_SAMPLES_PASSING, s));
			final boolean monomorphicApplies = s.size() > 1;
			setMonomorphic.add(monomorphicApplies ? new MonomorphicVariantContextFilter(none, s) : null);
		}

		final Set<LocusFunction> accepted = new HashSet<>(LOCUS_FUNCTION_LIST);
		final AnnotationUtils annotationUtils = AnnotationUtils.getInstance();
		final ProgressLogger progress = new ProgressLogger(log, 1000000, "read", "records");

		try (final ParallelVCFReader reader = new ParallelVCFReader(VCF.toPath(), false, NUM_THREADS);
				final VariantContextWriter writer = getWriter(header)) {
			writer.writeHeader(header);
			for (final VariantContext vc : reader) {
				progress.record(vc.getContig(), vc.getStart());
				recordsRead++;
				if (recordsRead % PROGRESS_INTERVAL == 0)
					log.info("Records read: " + recordsRead + ", kept so far: " + recordsKept
							+ String.format(" (%.1f%%)", 100.0 * recordsKept / recordsRead));
				// Rule 1: chromosome.
				if (chromosomeFilter.filterOut(vc)) {
					rejectedChromosome++;
					continue;
				}
				// Rule 2: some gene has all of its functions at this base in LOCUS_FUNCTION_LIST.
				if (genes != null && !locusFunctionOk(vc, genes, accepted, annotationUtils)) {
					rejectedLocusFunction++;
					continue;
				}
				// Rule 3: site quality.
				if (qualityFilter.filterOut(vc)) {
					rejectedQuality++;
					continue;
				}
				// Rule 4: strand flip, only without GQ.
				if (flipFilter != null && flipFilter.filterOut(vc)) {
					rejectedStrandFlip++;
					continue;
				}
				// Rule 5: not monomorphic across all donors (all hom-ref or all hom-var is not informative).
				if (allDonorsMonomorphic.filterOut(vc)) {
					rejectedMonomorphic++;
					continue;
				}
				// Rule 6: call rate, at either donor level (skipped when APPLY_CALL_RATE_FILTER is false).
				if (APPLY_CALL_RATE_FILTER && allDonorsCallRate.filterOut(vc) && !passesDonorSet(vc, setCallRate, setMonomorphic)) {
					rejectedCallRate++;
					continue;
				}
				writer.add(SLIM_RECORDS ? slim(vc) : vc);
				recordsKept++;
			}
		}
		logCounts();
	}

	private static boolean locusFunctionOk(final VariantContext vc, final OverlapDetector<Gene> genes, final Set<LocusFunction> accepted,
			final AnnotationUtils annotationUtils) {
		// the 1-base interval of the SNP.
		final Interval site = new Interval(vc.getContig(), vc.getStart(), vc.getStart());
		// every gene overlapping the SNP, with the locus function(s) of that gene at the SNP's base.  Empty if no gene overlaps.
		final Map<Gene, List<LocusFunction>> functionsByGene =
				annotationUtils.getFunctionalDataForIntervals(Collections.singletonList(site), genes, 0);
		// the SNP is usable if for at least one gene, every function at this base is in LOCUS_FUNCTION_LIST.
		final boolean anyGeneAccepted = functionsByGene.values().stream().anyMatch(functions -> accepted.containsAll(functions));
		return anyGeneAccepted;
	}

	private static boolean passesDonorSet(final VariantContext vc, final List<CallRateVariantContextFilter> callRate,
			final List<MonomorphicVariantContextFilter> monomorphic) {
		for (int i = 0; i < callRate.size(); i++) {
			if (callRate.get(i).filterOut(vc))
				continue;
			final MonomorphicVariantContextFilter m = monomorphic.get(i);
			if (m == null || !m.filterOut(vc))
				return true;
		}
		return false;
	}

	private VariantContextWriter getWriter(final VCFHeader header) {
		final VariantContextWriterBuilder builder = new VariantContextWriterBuilder()
				.setReferenceDictionary(header.getSequenceDictionary())
				.setOption(Options.INDEX_ON_THE_FLY)
				.setBuffer(8192)
				.setOutputFile(OUTPUT);
		if (NUM_THREADS > 1)
			builder.setOption(Options.USE_ASYNC_IO);
		return builder.build();
	}

	/** Log the counts as a table, and write the same table to REPORT if it was given. */
	private void logCounts() {
		final List<String> lines = new ArrayList<>();
		lines.add("Records filtered, by the first rule that rejected each record:");
		lines.add(String.format("  %-18s %14s %8s", "Rule", "Records", "% read"));
		lines.add(row("chromosome", rejectedChromosome));
		lines.add(row("locus function", rejectedLocusFunction));
		lines.add(row("site quality", rejectedQuality));
		lines.add(row("strand flip", rejectedStrandFlip));
		lines.add(row("monomorphic", rejectedMonomorphic));
		lines.add(row("call rate", rejectedCallRate));
		lines.add(row("kept", recordsKept));
		lines.add(row("read", recordsRead));
		lines.forEach(log::info);
		if (REPORT != null) {
			try (final PrintWriter out = new PrintWriter(IOUtil.openFileForWriting(REPORT))) {
				lines.forEach(out::println);
			}
		}
	}

	private String row(final String label, final long count) {
		final double pct = recordsRead > 0 ? 100.0 * count / recordsRead : 0;
		return String.format("  %-18s %,14d %7.2f%%", label, count, pct);
	}

	public static void main(final String[] args) {
		new PrefilterVcf().instanceMainWithExit(args);
	}
}
