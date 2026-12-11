package org.broadinstitute.dropseqrna.barnyard.digitalallelecounts;

import java.io.BufferedOutputStream;
import java.io.File;
import java.io.PrintStream;
import java.text.DecimalFormat;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.apache.commons.lang3.StringUtils;
import org.broadinstitute.dropseqrna.utils.io.ErrorCheckingPrintStream;
import org.broadinstitute.dropseqrna.utils.io.ParallelBgzfOutputStream;


public class GdacAlleleFrequencyWriter {

	private final DecimalFormat ratioFormat = new DecimalFormat("0.000");
	// Size of the buffer between the PrintStream and the output file / compressor, in bytes (1 MiB).
	private static final int OUTPUT_BUFFER_SIZE_BYTES = 1024 * 1024;
	private final PrintStream out;
	
	
	public GdacAlleleFrequencyWriter (File f) {
		this(f, 1);
	}
	
	/**
	 * @param f the output.  If its name ends in .gz it is written as BGZF blocks, which any gzip reader can read and
	 * which can be indexed to seek into the file.
	 * @param numThreads the number of threads that compress the output: with 1 the calling thread does
	 */
	public GdacAlleleFrequencyWriter (File f, int numThreads) {
		this.out = new ErrorCheckingPrintStream(new BufferedOutputStream(ParallelBgzfOutputStream.openFileForWriting(f, numThreads), OUTPUT_BUFFER_SIZE_BYTES));
	}
	
	public void writeHeader () {		
		List<String> header = Arrays.asList("chromosome", "position", "ref_allele", "alt_allele", "ref_reads", "alt_reads", "ref_umi", "alt_umi", "maf_reads", "maf_umi");
		String h = StringUtils.join(header, "\t");
		out.println(h);
	}
	
	public void writeLine (final DigitalAlleleCounts dac) {
		writeLine(new GdacAlleleFrequency(dac));
	}
	
	public void writeLine(final GdacAlleleFrequency f) {
				
		List<String> line = new ArrayList<>();
		line.addAll(Arrays.asList(f.getSnpInterval().getContig(), Integer.toString(f.getSnpInterval().getStart()), f.getRefAllele()+"", f.getAltAllele()+""));
		
		// if there are 0 reads on the ref/alt allele, get rid of this.
		if (f.getRefReadCount()+f.getAltReadCount()==0)
			return;
		
		line.add(Integer.toString(f.getRefReadCount()));
		line.add(Integer.toString(f.getAltReadCount()));
		
				
		// if there are 0 umis on the ref/alt allele, get rid of this.
		if (f.getRefUmiCount()+f.getAltUmiCount()==0)
			return;
				
		line.add(Integer.toString(f.getRefUmiCount()));
		line.add(Integer.toString(f.getAltUmiCount()));
		
		String readMaf=getRatioStringFormatted(f.getRefReadCount(), f.getAltReadCount(), ratioFormat);		
		String umiMaf=getRatioStringFormatted(f.getRefUmiCount(), f.getAltUmiCount(), ratioFormat);
		line.add(readMaf);
		line.add(umiMaf);
		
		
		String h = StringUtils.join(line, "\t");
		out.println(h);	
		
	}
	
	private String getRatioStringFormatted (int ref, int alt, DecimalFormat ratioFormat) {
		if (ref+alt==0)
			return ("NA");
		double maf = (double) alt/ (ref+alt);
		// if (Double.isInfinite(umiMaf)) 
		return (ratioFormat.format(maf));							
	}
	
	public void close () {
		this.out.close();
	}
	
	
}
