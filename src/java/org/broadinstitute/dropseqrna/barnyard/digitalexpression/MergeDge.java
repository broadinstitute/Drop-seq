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
package org.broadinstitute.dropseqrna.barnyard.digitalexpression;

import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.Log;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.Hidden;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.dropseqrna.barnyard.digitalexpression.tools.DGEMatrix;
import org.broadinstitute.dropseqrna.cmdline.DropSeq;
import org.broadinstitute.dropseqrna.utils.FileListParsingUtils;
import picard.cmdline.StandardOptionDefinitions;

import java.io.File;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

@CommandLineProgramProperties(
        summary = "Merges multiple Digital Gene Expression files into a single file",
        oneLineSummary = "Merge Digital Gene Expression files",
        programGroup = DropSeq.class
)
public class MergeDge
		extends AbstractTripletDgeWriterClp {

	private final Log log = Log.getInstance(MergeDge.class);

	@Argument(shortName = StandardOptionDefinitions.INPUT_SHORT_NAME, doc = "The DGE file to merge.  Can be used an arbirary number of times.")
	public List<File> INPUT;

	@Argument(doc = "The Prefix to add to every cell barcode so that cell barcodes seen "
			+ "in multiple DGEs can be differentiated.  A typical setting would be 'EXP1_', yielding barcodes like EXP1_ACTGACCGTTTG.  Must be"
			+ "invoked as many times as INPUT.", optional = true)
	public List<String> PREFIX;

	@Argument(shortName = StandardOptionDefinitions.OUTPUT_SHORT_NAME, doc="The output DGE file")
	public File OUTPUT;

	@Argument(doc="The expression value to set for missing values.  When two DGEs are merged, if one contains a gene annotation and the other does not, then all cells"
			+ "missing that gene have this expression value set.")
	public Float MISSING_VALUE=0f;

	@Argument(doc="Should the output DGE be formatted as integers?  Set this to true when merging normal DGE files.  Set to false "
			+ "if you're merging DGE files that you have performed some other transformations that change the expression results from "
			+ "quantized integers to a continuous variable")
	public Boolean INTEGER_FORMAT=true;

	@Argument(shortName = "FORMAT", doc="Write in standard DGE tabular format, or Drop-seq Matrix Market format")
	public DGEMatrix.FileFormat OUTPUT_FORMAT = DGEMatrix.FileFormat.DENSE;

	@Argument(shortName = "H", doc="If true, write a header in the DGE file.  If true, OUTPUT_FORMAT must == DENSE")
	public boolean OUTPUT_HEADER=true;

	@Argument(doc="How strict to be when merging DGE headers")
	public DgeHeaderMerger.Stringency HEADER_STRINGENCY = DgeHeaderMerger.Stringency.STRICT;

	@Argument(doc="Number of threads.  With more than 1, a .gz output is compressed as BGZF (valid gzip) on that many " +
			"threads.  The default of 1 keeps the stock gzip writer, unless USE_JDK_DEFLATER is true: then it writes BGZF " +
			"on the calling thread, with the faster libdeflate deflater.", optional = true)
	public int NUM_THREADS = 1;

	@Hidden
	@Argument(doc="Number of threads that compress a .gz output as BGZF.  1 compresses on the calling thread.  " +
			"If given, NUM_THREADS is ignored.", optional = true)
	public Integer WRITER_THREADS;

	@Override
	protected String[] customCommandLineValidation() {
		final String[] superErrors = super.customCommandLineValidation();
		if (NUM_THREADS < 1 || (WRITER_THREADS != null && WRITER_THREADS < 1)) {
			final ArrayList<String> list = new ArrayList<>(2);
			if (superErrors != null) {
				Collections.addAll(list, superErrors);
			}
			list.add("NUM_THREADS and WRITER_THREADS must be >= 1");
			return list.toArray(new String[0]);
		}
		if (OUTPUT_FORMAT == DGEMatrix.FileFormat.DENSE || !OUTPUT_HEADER) {
			return superErrors;
		} else {
			final ArrayList<String> list = new ArrayList<>(1);
			if (superErrors != null) {
                Collections.addAll(list, superErrors);
			}
			list.add("OUTPUT_HEADER==true is not supported if OUTPUT_FORMAT!=DENSE");
			return list.toArray(new String[0]);
		}
	}

	@Override
	protected int doWork() {
        if (PREFIX == null)
            PREFIX = new ArrayList<>();

        INPUT = FileListParsingUtils.expandFileList(INPUT);

		if (!PREFIX.isEmpty() && INPUT.size()!=PREFIX.size()) {
			log.error("Must have the same number of INPUT and PREFIX parameters, or else no PREFIXes can be specified");
			return 1;
		}
		for (final File f: INPUT)
			IOUtil.assertFileIsReadable(f);
		IOUtil.assertFileIsWritable(OUTPUT);

		if (INPUT.isEmpty()) return 0;

		mergeSparseMatrix();

		return 0;
	}

	private void mergeSparseMatrix() {
		DGEMatrix dge = readMatrix(0);
		for (int i=1; i<INPUT.size(); i++) {
            DGEMatrix dgeOther = readMatrix(i);
			log.info("Merging " + INPUT.get(i).getName());
			dge=dge.merge(dgeOther);
		}

        final DgeHeader mergedHeader;
        if (OUTPUT_HEADER) {
            mergedHeader = DgeHeaderMerger.mergeDgeHeaders(INPUT, PREFIX, HEADER_STRINGENCY);
			mergedHeader.addCommand(getCommandLine());
        } else {
            mergedHeader = null;
        }
		log.info("Writing output");
		// 0 is the stock gzip writer, which is what a single thread has always used.  With --USE_JDK_DEFLATER true even
		// one thread writes BGZF (on the calling thread), because that is how the faster libdeflate deflater is reached.
		final int compressionThreads;
		if (WRITER_THREADS != null) {
			compressionThreads = WRITER_THREADS;
		} else if (NUM_THREADS > 1) {
			compressionThreads = NUM_THREADS;
		} else {
			compressionThreads = Boolean.TRUE.equals(USE_JDK_DEFLATER) ? 1 : 0;
		}
		log.info("Compressing output with ", compressionThreads == 0 ? "stock gzip writer" : compressionThreads + " BGZF thread(s)");
		dge.writeFile(this.OUTPUT, INTEGER_FORMAT, OUTPUT_FORMAT, mergedHeader, compressionThreads);

		maybeWriteNamesFiles(dge);
	}

	private DGEMatrix readMatrix(final int which) {
        final String cellBarcodePrefix;
        if (PREFIX.isEmpty())
			cellBarcodePrefix = "";
		else
			cellBarcodePrefix = PREFIX.get(which);
        return DGEMatrix.parseFile(INPUT.get(which), cellBarcodePrefix);
    }

	/** Stock main method. */
	public static void main(final String[] args) {
		System.exit(new MergeDge().instanceMain(args));
	}

	protected void maybeWriteNamesFiles(DGEMatrix dge) {
		maybeWriteNamesFiles(dge.getGenes(), dge.getCellBarcodes());
	}
}
