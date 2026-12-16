/*
 * MIT License
 *
 * Copyright 2021 Broad Institute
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

import com.google.common.base.CharMatcher;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.metrics.MetricBase;
import htsjdk.samtools.metrics.MetricsFile;
import htsjdk.samtools.util.*;
import org.apache.commons.lang3.StringUtils;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.Hidden;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.dropseqrna.annotation.functionaldata.FunctionalData;
import org.broadinstitute.dropseqrna.barnyard.ChimericUmi.CHIMERIC_STRATEGY;
import org.broadinstitute.dropseqrna.barnyard.digitalexpression.UMICollection;
import org.broadinstitute.dropseqrna.cmdline.CustomCommandLineValidationHelper;
import org.broadinstitute.dropseqrna.cmdline.DropSeq;
import org.broadinstitute.dropseqrna.utils.FileListParsingUtils;
import org.broadinstitute.dropseqrna.utils.ObjectCounter;
import org.broadinstitute.dropseqrna.utils.BatchingIterable;
import org.broadinstitute.dropseqrna.utils.OrderedConcurrentMapper;
import org.broadinstitute.dropseqrna.utils.OutputWriterUtil;
import org.broadinstitute.dropseqrna.utils.SamHeaderUtil;
import org.broadinstitute.dropseqrna.utils.StringInterner;
import org.broadinstitute.dropseqrna.utils.io.ParallelBamWriter;
import org.broadinstitute.dropseqrna.utils.io.ParallelBgzfOutputStream;
import org.broadinstitute.dropseqrna.utils.readiterators.GeneFunctionProcessor;
import org.broadinstitute.dropseqrna.utils.readiterators.SamFileMergeUtil;
import org.broadinstitute.dropseqrna.utils.readiterators.SamHeaderAndIterator;
import org.broadinstitute.dropseqrna.utils.readiterators.UMIIterator;
import picard.cmdline.StandardOptionDefinitions;
import picard.nio.PicardHtsPath;

import java.io.BufferedWriter;
import java.io.OutputStreamWriter;
import java.io.File;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.Collectors;

@CommandLineProgramProperties(summary = "Identify UMIs assigned to multiple genes in the same cell, then mark reads for such cell and UMI "
		+ "by adjusting the MAPQ, and/or generate a report for genes and UMIs in selected cells.", oneLineSummary = "Mark reads with UMIs that are assigned to multiple genes.", programGroup = DropSeq.class)
public class MarkChimericReads extends GeneFunctionCommandLineBase {
	private static final Log log = Log.getInstance(MarkChimericReads.class);
	
	private static final CHIMERIC_STRATEGY DEFAULT_STRATEGY = CHIMERIC_STRATEGY.RETAIN_MOST_SUPPORTED;
	public static final String CHIMERIC_COLUMN = "CHIMERIC";

	@Argument(shortName = StandardOptionDefinitions.INPUT_SHORT_NAME, doc = "The input SAM or BAM file to analyze. This argument can accept wildcards, or a file with the "
			+ "suffix .bam_list that contains the locations of multiple BAM files", minElements = 1)
	public List<PicardHtsPath> INPUT;

	@Argument(shortName = StandardOptionDefinitions.OUTPUT_SHORT_NAME, doc = "SAM or BAM file with MAPQ of putative "
			+ "chimeric reads adjusted.", optional = true)
	public File OUTPUT;
	
	@Argument(doc="The strategy to use to detect and filter chimeric reads.  REMOVE_ALL marks all genes that share the same UMI on the same cell.  "
			+ "RETAIN_MOST_SUPPORTED retains the gene with the largest number of reads for a UMI/cell.  If RETAIN_MOST_SUPPORTED most suported gene is ambiguous,"
			+ "then all genes/UMI pairs are flagged as chimeric.", optional=false)
	public ChimericUmi.CHIMERIC_STRATEGY STRATEGY=DEFAULT_STRATEGY;

	@Argument(doc = "List of CELL_BARCODES to evaluate for chimeric reads.", optional=true)
	public File CELL_BC_FILE;

	@Argument(doc = "Tab-separated file with a row for each {CELL_BARCODE, MOLECULAR_BARCODE} found in selected cells, "
			+ "with the number of observations and chimeric status.  This file can end with .gz to be gzipped, which is recommended for larger data sets.", optional = true)
	public File OUTPUT_REPORT;

	@Argument(doc = "Produce report of number of unique {CELL_BARCODE, MOLECULAR_BARCODE}, and number marked.", shortName = StandardOptionDefinitions.METRICS_FILE_SHORT_NAME, optional = true)
	public File METRICS;

	@Argument(doc = "Mark as chimeric all reads in which the {CELL_BARCODE, MOLECULAR_BARCODE} is assigned to multiple genes.")
	public boolean MARK_UMI_REUSE = true;

	@Argument(doc = "Mark as chimeric reads with UMIs containing at least this many Ts.", optional = true)
	public Integer T_RICH_THRESHOLD;

	@Argument(doc = "Ignore reads with MAPQ < this when making chimeric determination.")
	public Integer READ_MQ = 10;

	@Argument(doc = "Tag in which to store original MAPQ, if read is marked as chimeric.  " + "Set to NULL to suppress tag creation.", optional = true)
	public String MAPQ_TAG = "YM";

	@Argument(doc = "Chimeric reads are tagged by setting MAPQ to this value.")
	public int CHIMERIC_MAPQ = 0;

	@Argument(doc = "The cell barcode tag.")
	public String CELL_BARCODE_TAG = "XC";

	@Argument(doc = "The molecular barcode tag.")
	public String MOLECULAR_BARCODE_TAG = "XM";

	@Argument(doc = "Number of threads used to read and decode the input BAM, in both passes.  With more than 1, the output BAM is also written on a separate thread.")
	public int NUM_THREADS = 1;

	@Hidden
	@Argument(doc = "Number of threads that encode and compress the output BAM.  1 uses the htsjdk writer (on its own thread if NUM_THREADS > 1).  "
			+ "More than 1 uses ParallelBamWriter; the output has the same records but different compressed block boundaries.  "
			+ "0 uses half of NUM_THREADS (at least 1).")
	public int WRITER_THREADS = 0;

	@Hidden
	@Argument(doc = "Number of threads that compress OUTPUT_REPORT when it ends with .gz.  The report is a BGZF file (also valid gzip).  "
			+ "1 compresses on the calling thread.  0 uses a quarter of NUM_THREADS (at least 1).")
	public int REPORT_WRITER_THREADS = 0;

	@Hidden
	@Argument(doc = "Number of threads that find the chimeric UMIs of each cell and format its report rows in the first pass.  "
			+ "1 does this on the calling thread.  More than 1 runs the cells on that many worker threads, with one more thread writing the results in cell order.  "
			+ "0 uses half of NUM_THREADS (at least 1).  The input readers are idle while the cells are processed.")
	public int CELL_THREADS = 0;

	@Hidden
	@Argument(doc = "Number of cells handed to a cell thread at a time.  A cell takes tens of microseconds, so batches keep the hand-off cheap.")
	public int CELL_BATCH_SIZE = 200;

	@Override
	protected String[] customCommandLineValidation() {
		if (OUTPUT != null) {
			IOUtil.assertFileIsWritable(OUTPUT);
		}
		if (OUTPUT_REPORT != null) {
			IOUtil.assertFileIsWritable(OUTPUT_REPORT);
		}

		final ArrayList<String> list = new ArrayList<>(1);
		if (OUTPUT == null && OUTPUT_REPORT == null) {
			list.add("It does not make sense for neither OUTPUT nor OUTPUT_REPORT to be set.");
		}
		if (NUM_THREADS < 1) {
			list.add("NUM_THREADS must be at least 1.");
		}
		if (CELL_THREADS < 0) {
			list.add("CELL_THREADS must be at least 0.");
		}
		if (CELL_BATCH_SIZE < 1) {
			list.add("CELL_BATCH_SIZE must be at least 1.");
		}
		if (REPORT_WRITER_THREADS < 0) {
			list.add("REPORT_WRITER_THREADS must be at least 0.");
		}
		if (WRITER_THREADS < 0) {
			list.add("WRITER_THREADS must be at least 0.");
		}
		return CustomCommandLineValidationHelper.makeValue(super.customCommandLineValidation(), list);
	}

	@Override
	protected int doWork() {
		INPUT = FileListParsingUtils.expandPicardHtsPathList(INPUT);

		// FIRST PASS: accumulate chimeric UMIs for each CBC, and optionally write report
		final Map<String, ChimericUmiCollection> chimerics = identifyChimericsAndWriteReport(MARK_UMI_REUSE, T_RICH_THRESHOLD);

		// PASS 2: Write BAM with chimeric reads marked.
		if (OUTPUT != null) {
			long numMarked = markReads(chimerics);
			log.info(numMarked + " reads marked chimeric.");
		}

		return 0;
	}

	private long markReads(final Map<String, ChimericUmiCollection> chimerics) {
		final GeneFunctionProcessor p = new GeneFunctionProcessor(GENE_NAME_TAG, GENE_STRAND_TAG, GENE_FUNCTION_TAG, false, STRAND_STRATEGY, LOCUS_FUNCTION_LIST, FUNCTIONAL_STRATEGY);
		
		long numMarked = 0;
		SamHeaderAndIterator headerAndIter = SamFileMergeUtil.mergeInputPaths(PicardHtsPath.toPaths(this.INPUT), false, SamReaderFactory.makeDefault(), NUM_THREADS);
		SamHeaderUtil.addPgRecord(headerAndIter.header, this);
		final int writerThreads = WRITER_THREADS > 0 ? WRITER_THREADS : Math.max(1, NUM_THREADS / 2);
		log.info("Encoding and compressing the output BAM with " + writerThreads + " thread(s)");
		final SAMFileWriter out = writerThreads > 1
				? ParallelBamWriter.open(headerAndIter.header, true, OUTPUT, writerThreads)
				: new SAMFileWriterFactory().setUseAsyncIo(NUM_THREADS > 1).makeSAMOrBAMWriter(headerAndIter.header, true, OUTPUT);
		ProgressLogger progLog = new ProgressLogger(log, 1000000, "marked");
		log.info("Marking chimeric UMIs in BAM");
		for (final SAMRecord rec : new IterableAdapter<>(headerAndIter.iterator)) {
			progLog.record(rec);
			// Parse the gene function tags, and get the interpreted gene for the given filters.
			// This does not modify the record, so no copy is needed.
			final FunctionalData fd = p.getSingleFunction(rec);
			
			// only process the record for chimeric tags if the read can be interpreted with one consistent gene.
			if (fd!=null) {
				String geneName = fd.getGene();
				String umi = rec.getStringAttribute(MOLECULAR_BARCODE_TAG);
				ChimericUmiCollection cuc = chimerics.get(rec.getStringAttribute(CELL_BARCODE_TAG));	
				if (cuc!=null && cuc.isChimericOrProblematic(umi, geneName)) {
					markChimeric(rec);
					++numMarked;
				}
			}						
			out.addAlignment(rec);
		}
		out.close();
		CloserUtil.close(headerAndIter.iterator);
		return numMarked;
	}

	private void markChimeric(final SAMRecord rec) {
		if (MAPQ_TAG != null) {
			rec.setAttribute(MAPQ_TAG, rec.getMappingQuality());
		}
		rec.setMappingQuality(CHIMERIC_MAPQ);
	}

	private static void writePerTranscriptHeader(final BufferedWriter out) {
		String[] header = { GatherMolecularBarcodeDistributionByGene.COLUMN_LABEL.CELL_BARCODE.toString(),
				GatherMolecularBarcodeDistributionByGene.COLUMN_LABEL.GENE.toString(),
				GatherMolecularBarcodeDistributionByGene.COLUMN_LABEL.MOLECULAR_BARCODE.toString(),
				GatherMolecularBarcodeDistributionByGene.COLUMN_LABEL.NUM_OBS.toString(), CHIMERIC_COLUMN};
		String h = StringUtils.join(header, "\t");
		OutputWriterUtil.writeResult(h, out);
	}
	
	/**
	 * Appends one report row per UMI of one gene of one cell.
	 * @return the number of rows written for chimeric UMIs
	 */
	private static long appendPerTranscriptStats(final String gene, final String cellBarcode, final ObjectCounter<String> counts,
			final ChimericUmiCollection chimerics, final StringBuilder out) {
		// The counter is a HashMap, so sort the UMIs to make the report order deterministic.  Only the UMIs of one
		// gene of one cell are sorted at a time.
		final List<String> sortedKeys = new ArrayList<>(counts.getKeys());
		Collections.sort(sortedKeys);
		long numChimeric = 0;
		for (final String key : sortedKeys) {
			final boolean chimeric = chimerics.isChimericOrProblematic(key, gene);
			if (chimeric) {
				++numChimeric;
			}
			out.append(cellBarcode).append('\t').append(gene).append('\t').append(key).append('\t')
					.append(counts.getCountForKey(key)).append('\t').append(chimeric).append('\n');
		}
		return numChimeric;
	}

	/**
     * @return Map with key=CBC, value=Set of chimeric UMIs for that CBC
     */
    private Map<String, ChimericUmiCollection> identifyChimericsAndWriteReport(boolean markUmiReuse, Integer tRichThreshold) {
        final BufferedWriter report_out;
        if (OUTPUT_REPORT != null) {
            IOUtil.assertFileIsWritable(OUTPUT_REPORT);
            final int reportWriterThreads = REPORT_WRITER_THREADS > 0 ? REPORT_WRITER_THREADS : Math.max(1, NUM_THREADS / 4);
            log.info("Compressing OUTPUT_REPORT with " + reportWriterThreads + " thread(s)");
            report_out = new BufferedWriter(new OutputStreamWriter(ParallelBgzfOutputStream.openFileForWriting(OUTPUT_REPORT, reportWriterThreads)));

            writePerTranscriptHeader(report_out);
        } else {
            report_out = null;
        }
        
        // Set up the cell barcodes.  Can be null to try and repair the whole BAM.
        final Set<String> cellBarcodes=getCellBarcodes();       

		final List<Path> inputPaths = PicardHtsPath.toPaths(this.INPUT);
        PeekableIterator<UMICollection> umiIterator = new PeekableIterator<>(
                new UMIIterator.UMIIteratorBuilder(SamFileMergeUtil.mergeInputPaths(inputPaths, false, SamReaderFactory.makeDefault(), NUM_THREADS),
                        GENE_NAME_TAG, GENE_STRAND_TAG, GENE_FUNCTION_TAG,
                        this.STRAND_STRATEGY, this.LOCUS_FUNCTION_LIST, this.FUNCTIONAL_STRATEGY, this.CELL_BARCODE_TAG, this.MOLECULAR_BARCODE_TAG,
                        this.READ_MQ).setCellBarcodes(cellBarcodes).cellFirstSort(true).backgroundSpill(NUM_THREADS > 1).build());

        // Remember {CBC, UMI, Gene} pairs to be marked chimeric
        final Map<String, ChimericUmiCollection> chimerics = new HashMap<>();
        final MarkChimericReadMetrics metrics = new MarkChimericReadMetrics();

        // progress logger
        final ProgressLogger progLog = new ProgressLogger(log, 10000, "cells chimeric marked");

        // The calling thread reads the UMIs of each cell, in cell order.  The cells are processed in batches, on
        // CELL_THREADS worker threads, and one thread consumes the results in the original order.
        final Iterator<CellUmis> cells = new CellUmisIterator(umiIterator, progLog);

        final boolean writeReport = report_out != null;
        final int numWorkers = CELL_THREADS > 0 ? CELL_THREADS : Math.max(1, NUM_THREADS / 2);
        log.info("Finding chimeric UMIs with " + numWorkers + " cell thread(s)");
        new OrderedConcurrentMapper.Builder<List<CellUmis>, StringInterner, List<CellResult>>()
                .withIterable(new BatchingIterable<>(cells, CELL_BATCH_SIZE))
                // One more thread than the workers for the thread that consumes the results.
                .withNumThreads(numWorkers == 1 ? 1 : numWorkers + 1)
                .withMaxItems(MAX_BATCHES_PER_THREAD * numWorkers)
                // Genes are reused across many cells, so share the strings within a thread.
                .withPerThreadFactory(StringInterner::new)
                .withMapper((final List<CellUmis> batch, final StringInterner interner) ->
                        batch.stream().map(cell -> processCell(cell, interner, markUmiReuse, tRichThreshold, writeReport)).collect(Collectors.toList()))
                .withConsumer(batch -> {
                    for (final CellResult result : batch) {
                        // Cells without chimeric or problematic UMIs are not needed when marking reads, so do not retain them.
                        if (result.chimerics != null) {
                            chimerics.put(result.cellBarcode, result.chimerics);
                        }
                        metrics.merge(result.metrics);
                        if (result.report != null) {
                            try {
                                report_out.write(result.report);
                            } catch (IOException e) {
                                throw new RuntimeIOException("Exception writing " + OUTPUT_REPORT, e);
                            }
                        }
                    }
                })
                .build()
                .execute();
        CloserUtil.close(umiIterator);
        
        log.info("Total cell/UMIs observed [" +metrics.NUM_UMIS+"] Marked Chimeric [" + metrics.NUM_MARKED_UMIS+"] % ["+ String.format("%.2f%%",metrics.getPercentMarked())+"]");
        
        try {
            if (report_out != null) {
                report_out.close();
            }
        } catch (IOException e) {
            throw new RuntimeIOException("Exception writing " + OUTPUT_REPORT, e);
        }

        if (METRICS != null) {
            final MetricsFile<MarkChimericReadMetrics, Integer> metricsFile = new MetricsFile<>();
            metricsFile.addMetric(metrics);
            metricsFile.write(METRICS);
        }

        return chimerics;
    }
    
    private Set<String> getCellBarcodes () {
		if (CELL_BC_FILE==null)  {
			log.info("No cell barcode file - will process all cell barcodes");
			return null;
        }        	        
         	
		Set<String> cellBarcodes=new HashSet<>(ParseBarcodeFile.readCellBarcodeFile(CELL_BC_FILE));
    	log.info("Found " + cellBarcodes.size()+ " cell barcodes in file");
    	return cellBarcodes;
	}
	
	public static class MarkChimericReadMetrics extends MetricBase {
		public long NUM_UMIS;
		public long NUM_MARKED_UMIS;
		public long NUM_T_RICH_UMIS;
		public long NUM_REUSED_UMIS;
		
		public double getPercentMarked () {
			return ((double) NUM_MARKED_UMIS / (double) NUM_UMIS)*100;
		}

		/**
		 * Adds the non-calculated metrics (which is all of them)
		 */
		public void merge(final MarkChimericReadMetrics metric) {
			this.NUM_UMIS += metric.NUM_UMIS;
			this.NUM_MARKED_UMIS += metric.NUM_MARKED_UMIS;
			this.NUM_T_RICH_UMIS += metric.NUM_T_RICH_UMIS;
			this.NUM_REUSED_UMIS += metric.NUM_REUSED_UMIS;
		}
	}

	/** Bounds the batches that have been read but not yet consumed, per worker thread. */
	private static final int MAX_BATCHES_PER_THREAD = 4;

	/** All the UMI collections of one cell, as read from the sorted UMI iterator. */
	private static final class CellUmis {
		private final String cellBarcode;
		private final List<UMICollection> umiCollections;

		private CellUmis(final String cellBarcode, final List<UMICollection> umiCollections) {
			this.cellBarcode = cellBarcode;
			this.umiCollections = umiCollections;
		}
	}

	/** Groups the cell-sorted UMI collections of the iterator into one {@link CellUmis} per cell. */
	private static final class CellUmisIterator implements Iterator<CellUmis> {
		private final PeekableIterator<UMICollection> umiIterator;
		private final ProgressLogger progLog;

		private CellUmisIterator(final PeekableIterator<UMICollection> umiIterator, final ProgressLogger progLog) {
			this.umiIterator = umiIterator;
			this.progLog = progLog;
		}

		@Override
		public boolean hasNext() {
			return umiIterator.hasNext();
		}

		@Override
		public CellUmis next() {
			final String cellBarcode = umiIterator.peek().getCellBarcode();
			progLog.record(cellBarcode, 0);
			final List<UMICollection> umiCollectionsForCell = new ArrayList<>();
			while (umiIterator.hasNext() && cellBarcode.equals(umiIterator.peek().getCellBarcode())) {
				umiCollectionsForCell.add(umiIterator.next());
			}
			return new CellUmis(cellBarcode, umiCollectionsForCell);
		}
	}

	/** What the first pass learns about one cell. */
	private static final class CellResult {
		private final String cellBarcode;
		/** null if the cell has no chimeric or problematic UMIs. */
		private final ChimericUmiCollection chimerics;
		private final MarkChimericReadMetrics metrics;
		/** The report rows of the cell, or null if no report is written. */
		private final String report;

		private CellResult(final String cellBarcode, final ChimericUmiCollection chimerics, final MarkChimericReadMetrics metrics, final String report) {
			this.cellBarcode = cellBarcode;
			this.chimerics = chimerics;
			this.metrics = metrics;
			this.report = report;
		}
	}

	/**
	 * Finds the chimeric UMIs of one cell and formats its report rows.  Touches no shared mutable state, so any number of
	 * cells can be processed at the same time as long as each thread has its own interner.
	 */
	private CellResult processCell(final CellUmis cell, final StringInterner geneStringCache, final boolean markUmiReuse,
			final Integer tRichThreshold, final boolean writeReport) {
		final MarkChimericReadMetrics metrics = new MarkChimericReadMetrics();
		final ChimericUmiCollection cuc = new ChimericUmiCollection(cell.cellBarcode, this.STRATEGY);
		// only add items if you want to find chimeras later.  If polyA only then this is false.
		if (markUmiReuse) {
			for (final UMICollection umiC : cell.umiCollections) {
				cuc.add(geneStringCache.intern(umiC.getGeneName()), umiC.getMolecularBarcodeCounts());
			}
		}
		// finalize the collection.
		cuc.buildChimericUmis();

		if (markUmiReuse) {
			// Count number of UMIs for this CBC in case emitting metrics file.
			metrics.NUM_UMIS += cuc.getTotalUMIs();
			metrics.NUM_REUSED_UMIS += cuc.getTotalUMisChimeric();
		}

		if (tRichThreshold != null) {
			final Set<String> umisForCellBarcode = new HashSet<>();
			cell.umiCollections.forEach(umiCollection -> umisForCellBarcode.addAll(umiCollection.getMolecularBarcodeCounts().getKeys()));
			if (!markUmiReuse && METRICS != null) {
				// Count number of UMIs for this CBC in case emitting metrics file, and not counted above
				metrics.NUM_UMIS += cell.umiCollections.stream().mapToLong(umiCollection -> umiCollection.getMolecularBarcodeCounts().getSize()).sum();
			}
			final CharMatcher tMatcher = CharMatcher.is('T');
			final Collection<String> polyTUmis = umisForCellBarcode.stream().filter(umi -> tMatcher.countIn(umi) >= tRichThreshold).collect(Collectors.toList());
			metrics.NUM_T_RICH_UMIS += polyTUmis.size();
			polyTUmis.forEach(cuc::registerProblematicUmi);
		}

		String report = null;
		if (writeReport) {
			final StringBuilder sb = new StringBuilder();
			for (final UMICollection batch : cell.umiCollections) {
				metrics.NUM_MARKED_UMIS += appendPerTranscriptStats(batch.getGeneName(), batch.getCellBarcode(), batch.getMolecularBarcodeCounts(), cuc, sb);
			}
			report = sb.toString();
		}
		return new CellResult(cell.cellBarcode, cuc.isEmpty() ? null : cuc, metrics, report);
	}

	/** Stock main method. */
	public static void main(final String[] args) {
		new MarkChimericReads().instanceMainWithExit(args);
	}
}
