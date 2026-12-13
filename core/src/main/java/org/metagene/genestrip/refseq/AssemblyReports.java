/*
 * 
 * “Commons Clause” License Condition v1.0
 * 
 * The Software is provided to you by the Licensor under the License, 
 * as defined below, subject to the following condition.
 * 
 * Without limiting other conditions in the License, the grant of rights under the License 
 * will not include, and the License does not grant to you, the right to Sell the Software.
 * 
 * For purposes of the foregoing, “Sell” means practicing any or all of the rights granted 
 * to you under the License to provide to third parties, for a fee or other consideration 
 * (including without limitation fees for hosting or consulting/ support services related to 
 * the Software), a product or service whose value derives, entirely or substantially, from the 
 * functionality of the Software. Any license notice or attribution required by the License 
 * must also include this Commons Clause License Condition notice.
 * 
 * Software: genestrip
 * 
 * License: Apache 2.0
 * 
 * Licensor: Daniel Pfeifer (daniel.pfeifer@progotec.de)
 * 
 */
package org.metagene.genestrip.refseq;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.EnumSet;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyQuality;

/**
 * NCBI's assembly reports, one per assembly, which list the RefSeq accession of each of its sequences.
 * <p>
 * The accession catalog of a RefSeq release names sequences but carries no assembly accession, and the
 * assembly summary names assemblies but not their sequences. The assembly report is what ties the
 * two: it is the only place that says which sequences make up an assembly. Earlier this was guessed
 * from the catalog, by summing the lengths of consecutive accessions and looking the sum up in the
 * summary; in densely sequenced species that grouped sequences of neighbouring assemblies together and
 * left over a quarter of the bases of complete genomes unassigned.
 */
public final class AssemblyReports {
	/** The directory below the common RefSeq directory that holds the reports. */
	public static final String DIR = "assembly_reports";

	/** What the name of a report adds to the assembly's directory name. */
	public static final String SUFFIX = "_assembly_report.txt";

	/** What a report file holds in place of the report NCBI does not have. */
	public static final String MISSING_MARKER = "# No assembly report on the server.";

	private AssemblyReports() {
	}

	/** One row of the assembly summary that a report is wanted for. */
	public static final class Entry {
		private final String ftpPath;
		private final String dirName;
		private final int taxId;
		private final AssemblyQuality level;
		private final boolean reference;

		Entry(String ftpPath, String dirName, int taxId, AssemblyQuality level, boolean reference) {
			this.ftpPath = ftpPath;
			this.dirName = dirName;
			this.taxId = taxId;
			this.level = level;
			this.reference = reference;
		}

		/**
		 * Returns the assembly's directory on NCBI's server, as the summary states it.
		 *
		 * @return the URL of the directory
		 */
		public String getFtpPath() {
			return ftpPath;
		}

		/**
		 * Returns the name of the report file, which is the one it has on the server.
		 *
		 * @return the file name
		 */
		public String getReportFileName() {
			return dirName + SUFFIX;
		}

		/**
		 * Returns the tax id the summary files the assembly under.
		 *
		 * @return the tax id
		 */
		public int getTaxId() {
			return taxId;
		}

		/**
		 * Returns the assembly level the summary records.
		 *
		 * @return the level
		 */
		public AssemblyQuality getLevel() {
			return level;
		}

		/**
		 * Returns whether the summary marks the assembly as its species' reference genome.
		 *
		 * @return whether it is the reference genome
		 */
		public boolean isReference() {
			return reference;
		}
	}

	/**
	 * Maps RefSeq categories to the groups of the assembly summary whose assemblies they hold. Most
	 * categories are a group of the same name. {@code plasmid} holds the plasmids of bacteria and
	 * archaea, {@code mitochondrion} and {@code plastid} the organelles of the eukaryotic groups, and
	 * {@code complete} and {@code other} may hold anything, so they stand for every group.
	 *
	 * @param categories the categories a project reads
	 * @return the summary groups, or {@code null} for all of them
	 */
	public static Set<String> summaryGroups(Collection<RefSeqCategory> categories) {
		Set<String> groups = new HashSet<>();
		for (RefSeqCategory c : categories) {
			switch (c) {
			case COMPLETE:
			case OTHER:
				return null;
			case PLASMID:
				groups.add(RefSeqCategory.BACTERIA.getDirectory());
				groups.add(RefSeqCategory.ARCHAEA.getDirectory());
				break;
			case MITOCHONDRION:
			case PLASTID:
				for (RefSeqCategory e : EnumSet.of(RefSeqCategory.FUNGI, RefSeqCategory.INVERTEBRATE,
						RefSeqCategory.PLANT, RefSeqCategory.PROTOZOA, RefSeqCategory.VERTEBRATE_MAMMALIAN,
						RefSeqCategory.VERTEBRATE_OTHER)) {
					groups.add(e.getDirectory());
				}
				break;
			default:
				groups.add(c.getDirectory());
			}
		}
		return groups;
	}

	/**
	 * Reads the rows of the assembly summary at the given levels and of the given groups.
	 *
	 * @param summaryFile the {@code assembly_summary_refseq.txt}
	 * @param levels      the levels wanted
	 * @param groups      the groups wanted, or {@code null} for all
	 * @return the rows, in the order of the file
	 * @throws IOException if the file cannot be read
	 */
	public static List<Entry> readSummary(File summaryFile, Set<AssemblyQuality> levels, Set<String> groups)
			throws IOException {
		List<Entry> entries = new ArrayList<>();
		try (BufferedReader reader = new BufferedReader(
				new InputStreamReader(new FileInputStream(summaryFile), StandardCharsets.UTF_8))) {
			String line;
			while ((line = reader.readLine()) != null) {
				if (line.startsWith("#")) {
					continue;
				}
				String[] f = line.split("\t", -1);
				if (f.length < 25) {
					continue;
				}
				AssemblyQuality level = AssemblyQuality.fromString(f[11], f[10]);
				if (!levels.contains(level) || (groups != null && !groups.contains(f[24]))) {
					continue;
				}
				// The summary writes the directory with a slash at the end, which is not part of its name.
				String ftpPath = f[19].endsWith("/") ? f[19].substring(0, f[19].length() - 1) : f[19];
				int slash = ftpPath.lastIndexOf('/');
				if (slash < 0 || slash == ftpPath.length() - 1) {
					continue;
				}
				int taxId;
				try {
					taxId = Integer.parseInt(f[5]);
				} catch (NumberFormatException e) {
					continue;
				}
				entries.add(new Entry(ftpPath, ftpPath.substring(slash + 1), taxId, level,
						"reference genome".equals(f[4])));
			}
		}
		return entries;
	}

	/**
	 * Reads the RefSeq accessions of an assembly's sequences off its report, in the order the report
	 * lists them. A report that is missing, empty or the marker for one NCBI does not have gives none.
	 *
	 * @param report the report file
	 * @return the accessions, versions included
	 * @throws IOException if the file exists but cannot be read
	 */
	public static List<String> readRefSeqAccessions(File report) throws IOException {
		if (!report.exists()) {
			return Collections.emptyList();
		}
		List<String> accessions = new ArrayList<>();
		int column = -1;
		try (BufferedReader reader = new BufferedReader(
				new InputStreamReader(new FileInputStream(report), StandardCharsets.UTF_8))) {
			String line;
			while ((line = reader.readLine()) != null) {
				if (line.startsWith("# Sequence-Name")) {
					// The header names the columns; the RefSeq accession is looked up by its name.
					String[] h = line.substring(2).split("\t", -1);
					for (int i = 0; i < h.length; i++) {
						if ("RefSeq-Accn".equals(h[i].trim())) {
							column = i;
						}
					}
				} else if (!line.startsWith("#") && column >= 0) {
					String[] f = line.split("\t", -1);
					if (f.length > column && !f[column].isEmpty() && !"na".equals(f[column])) {
						accessions.add(f[column]);
					}
				}
			}
		}
		return accessions;
	}
}
