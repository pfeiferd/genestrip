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
package org.metagene.genestrip.goals;
import java.nio.charset.StandardCharsets;

import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyEntry;
import org.metagene.genestrip.goals.genbank.FastaFilesGenbankDownloadGoal;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AdapterKMers;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

/**
 * Produces the mapping from additional local fasta files to their taxonomic node, combining entries listed in
 * the project's additional file with the genbank-derived assembly entries. A line with {@code adapter}
 * in place of the tax id names an adapter file instead of a genome and is left out of the mapping. The
 * <i>k</i>-mers of these files and of those {@code adapterFastas} names are offered through
 * {@link #getAdapterKMers()} for the database to leave out.
 *
 * @param <P> the project type
 */
public class AdditionalFastasGoal<P extends GSProject> extends ObjectGoal<Map<File, TaxIdNode>, P> {
	private static final CSVFormat FORMAT = CSVFormat.DEFAULT.builder().setQuote(null).setCommentMarker('#')
			.setDelimiter(' ').setRecordSeparator('\n').build();

	private final ObjectGoal<TaxTree, P> taxTreeGoal;
	private final ObjectGoal<Map<TaxIdNode, List<AssemblyEntry>>, P> fromGenbank;
	private final FastaFilesGenbankDownloadGoal fastaFilesGenbankDownloadGoal;
	// The fasta files the lines with the adapter tax id name, and their k-mers.
	private List<File> adapterFiles;
	private AdapterKMers adapterKMers;

	/**
	 * Creates the goal, wiring the tax tree, the Genbank assembly entries and the Genbank FASTA download goal.
	 *
	 * @param project the project
	 * @param key     the key under which this goal is registered
	 * @param taxTreeGoal goal providing the taxonomy tree
	 * @param fromGenbank goal providing the assembly entries per tax id node
	 * @param fastaFilesGenbankDownloadGoal goal providing the downloaded Genbank FASTA files
	 * @param dependencies additional goal dependencies
	 */
	@SafeVarargs
	public AdditionalFastasGoal(P project, GoalKey key, ObjectGoal<TaxTree, P> taxTreeGoal,
			ObjectGoal<Map<TaxIdNode, List<AssemblyEntry>>, P> fromGenbank,
			FastaFilesGenbankDownloadGoal fastaFilesGenbankDownloadGoal, Goal<P>... dependencies) {
		super(project, key, append(dependencies, taxTreeGoal, fromGenbank, fastaFilesGenbankDownloadGoal));
		this.taxTreeGoal = taxTreeGoal;
		this.fromGenbank = fromGenbank;
		this.fastaFilesGenbankDownloadGoal = fastaFilesGenbankDownloadGoal;
	}

	@Override
	protected void doMakeThis() {
		TaxTree taxTree = taxTreeGoal.get();
		Map<File, TaxIdNode> res = new HashMap<File, TaxIdNode>();
		List<File> adapters = new ArrayList<File>();
		File additonalEntryFile = getProject().getAdditionalFile();
		if (additonalEntryFile.exists()) {
			try (CSVParser parser = FORMAT
					.parse(new InputStreamReader(StreamProvider.getInputStreamForFile(additonalEntryFile), StandardCharsets.UTF_8))) {
				for (CSVRecord record : parser) {
					String taxid = record.get(0);
					String fastaFilePath = record.get(1);
					if (AdapterFastaGoal.ADAPTER_KEYWORD.equals(taxid)) {
						// Not a genome: an adapter file, see below.
						continue;
					}
					TaxIdNode node = taxTree.getNodeByTaxId(taxid);
					if (node != null) {
						File file = getProject().fastaFileFromPath(fastaFilePath);
						if (file != null) {
							res.put(file, node);
						} else if (getLogger().isWarnEnabled()) {
							getLogger().warn("Ignoring missing file " + fastaFilePath + ".");
						}
					} else {
						if (getLogger().isWarnEnabled()) {
							getLogger()
									.warn("Unknown taxid in additional file (omitting fasta files for it): " + taxid);
						}
					}
				}
			} catch (IOException e) {
				throw new RuntimeException(e);
			}
		}
		for (TaxIdNode node : fromGenbank.get().keySet()) {
			for (AssemblyEntry entry : fromGenbank.get().get(node)) {
				File file = fastaFilesGenbankDownloadGoal.entryToFile(entry);
				res.put(file, node);
			}
		}

		// The adapter files: those adapterFastas names and those named in additional.txt under the
		// adapter tax id. Their k-mers are to be left out of the database.
		for (String name : AdapterFastaGoal.adapterFileNames(getProject())) {
			File file = getProject().fastaFileFromPath(name);
			if (file != null) {
				adapters.add(file);
			} else if (getLogger().isWarnEnabled()) {
				getLogger().warn("Ignoring missing adapter file " + name + ".");
			}
		}
		try {
			adapterFiles = adapters;
			adapterKMers = adapters.isEmpty() ? null
					: AdapterKMers.read(adapters, intConfigValue(GSConfigKey.KMER_SIZE),
							booleanConfigValue(GSConfigKey.ENABLE_LOWERCASE_BASES));
		} catch (IOException e) {
			throw new RuntimeException(e);
		}
		if (adapterKMers != null && getLogger().isInfoEnabled()) {
			getLogger().info("Adapter k-mers to leave out: " + adapterKMers.size() + " from " + adapters);
		}
		set(res);
	}

	/**
	 * Returns the adapter fasta files: those {@code adapterFastas} names and those the lines with
	 * {@code adapter} in place of the tax id name.
	 *
	 * @return the files, possibly empty
	 */
	public List<File> getAdapterFiles() {
		get();
		return adapterFiles;
	}

	/**
	 * Returns the <i>k</i>-mers of the adapter fasta files, which a database leaves out.
	 *
	 * @return the <i>k</i>-mers, or {@code null} if there are no adapter files
	 */
	public AdapterKMers getAdapterKMers() {
		get();
		return adapterKMers;
	}
}
