package org.broadinstitute.dropseqrna.barnyard.digitalallelecounts;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.Function;

import org.broadinstitute.dropseqrna.utils.io.ReadAheadTextFile;
import org.broadinstitute.dropseqrna.utils.io.TabDelimitedLine;

import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.Log;
import picard.util.TabbedTextFileWithHeaderParser;
import picard.util.TabbedTextFileWithHeaderParser.Row;

/**
 * Reads GatherDigitalAlleleCounts allele frequency output into two different forms:
 * 1) A simple map from the interval to the UMI minor allele frequency
 * 2) Reconstruct the list of GdacAlleleFrequency objects that generated this file 
 * @author nemesh
 *
 */
public class GdacAlleleFrequencyReader {

	private final File inputFile;
	private static final Log log = Log.getInstance(GdacAlleleFrequencyReader.class);
	private List<String> expectedHeaderFull = new ArrayList<String>(Arrays.asList("chromosome", "position", "ref_allele", "alt_allele", 
			"ref_reads", "alt_reads", "ref_umi", "alt_umi", "maf_reads", "maf_umi"));
	
	private List<String> expectedHeaderMinimum = new ArrayList<String>(Arrays.asList("chromosome", "position", "maf_umi"));
	
	
	public GdacAlleleFrequencyReader (final File inputFile) {
		this.inputFile=inputFile;	
	}
	
	/**
	 * Simple map of Interval to minor allele frequency (as determined by UMI counts)
	 * @return Map of Interval to minor allele frequency (as determined by UMI counts)
	 */
	public Map<Interval, Double> getUmiAlleleFrequencyMap () {
		TabbedTextFileWithHeaderParser parser = new TabbedTextFileWithHeaderParser(this.inputFile);
		validateHeader(parser.getColumnNames(), expectedHeaderMinimum);
		
		Map<Interval, Double> result = new HashMap<>();
		
		Iterator<Row> iter = parser.iterator();
		
 		// parse each line into the map
		while (iter.hasNext()) {
			Row r = iter.next();
			Interval i = parseInterval(r);
			double maf = Double.parseDouble(r.getField("maf_umi"));
			result.put(i, maf);						
		}
		parser.close();		
		return result;
	}
	
	private Interval parseInterval(Row r) {
		int pos = Integer.parseInt(r.getField("position"));
		Interval i = new Interval (r.getField("chromosome"), pos, pos);
		return (i);
	}
	
	/**
	 * Parse the input file, and return a list of GdacAlleleFrequency objects
	 * @return The GdacAlleleFrequency list that generated the input file.
	 */
	public List<GdacAlleleFrequency> parseFile () {
		final List<GdacAlleleFrequency> result = new ArrayList<>();
		final ReadAheadTextFile<GdacAlleleFrequency> lines = new ReadAheadTextFile<>(this.inputFile, this::lineParser, Runnable::run);
		lines.forEachRemaining(result::add);
		lines.close();
		return result;
	}

	/**
	 * @param header the header line of a file of this kind, with all the columns of a full report, in any order
	 * @return a function that parses a data line of the file.  It looks only at the fields it needs, so it can be
	 * used on the threads that read ahead.
	 * @throws IllegalArgumentException if the header lacks columns
	 */
	public Function<String, GdacAlleleFrequency> lineParser (final String header) {
		final List<String> columns = Arrays.asList(header.split("\\t", -1));
		validateHeader(new HashSet<>(columns), expectedHeaderFull);
		final int chromosome = columns.indexOf("chromosome");
		final int position = columns.indexOf("position");
		final int refAllele = columns.indexOf("ref_allele");
		final int altAllele = columns.indexOf("alt_allele");
		final int refReads = columns.indexOf("ref_reads");
		final int altReads = columns.indexOf("alt_reads");
		final int refUmi = columns.indexOf("ref_umi");
		final int altUmi = columns.indexOf("alt_umi");
		return line -> {
			final int pos = Integer.parseInt(TabDelimitedLine.field(line, position));
			return new GdacAlleleFrequency(new Interval(TabDelimitedLine.field(line, chromosome), pos, pos),
					TabDelimitedLine.field(line, refAllele).charAt(0), TabDelimitedLine.field(line, altAllele).charAt(0),
					Integer.parseInt(TabDelimitedLine.field(line, refReads)), Integer.parseInt(TabDelimitedLine.field(line, altReads)),
					Integer.parseInt(TabDelimitedLine.field(line, refUmi)), Integer.parseInt(TabDelimitedLine.field(line, altUmi)));
		};
	}

	private void validateHeader (Set<String> header, List<String> expectedHeader) {
		// validate that the expected header lines are contained				
		if (!header.containsAll(expectedHeader)) {			
			log.error("Parsing cell contamination map, expected header values" + expectedHeader.toString());
			log.error("File header ", header.toString());
			throw new IllegalArgumentException("Cell contamination file has the wrong headers!");
		}
	}
}
