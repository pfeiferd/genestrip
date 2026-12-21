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
import org.metagene.genestrip.refseq.StoreKMerFilter;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyEntry;
import org.metagene.genestrip.goals.genbank.FastaFilesGenbankDownloadGoal;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

/**
 * Produces the mapping from additional local fasta files to their taxonomic node, combining entries listed in
 * the project's additional file with the genbank-derived assembly entries.
 * <p>
 * The adapter files are in the mapping as well, under {@link #ADAPTER_NODE}: those {@code adapterFastas}
 * names and those a line of {@code additional.txt} names with {@code adapter} in place of the tax id.
 * They are no genomes. {@link AdapterKMersGoal} reads their <i>k</i>-mers, and the goals that read the
 * genomes pass them over.
 *
 * @param <P> the project type
 */
public class AdditionalFastasGoal<P extends GSProject> extends ObjectGoal<Map<File, TaxIdNode>, P> {
	private static final CSVFormat FORMAT = CSVFormat.DEFAULT.builder().setQuote(null).setCommentMarker('#')
			.setDelimiter(' ').setRecordSeparator('\n').build();

	private final ObjectGoal<TaxTree, P> taxTreeGoal;
	private final ObjectGoal<Map<TaxIdNode, List<AssemblyEntry>>, P> fromGenbank;
	private final FastaFilesGenbankDownloadGoal fastaFilesGenbankDownloadGoal;
	private final AdapterFastaGoal<P> adapterFastaGoal;

	/**
	 * What a line of {@code additional.txt} has in place of the tax id to name an adapter file rather
	 * than a genome, and the tax id of {@link #ADAPTER_NODE}.
	 */
	public static final String ADAPTER_KEY = "adapter";

	/**
	 * The node the adapter files are mapped to. It is not in the tax tree: its tax id is
	 * {@value #ADAPTER_KEY}, which no taxon has.
	 */
	public static final TaxIdNode ADAPTER_NODE = new TaxIdNode(ADAPTER_KEY);


	/**
	 * Creates the goal, wiring the tax tree, the Genbank assembly entries and the Genbank FASTA download goal.
	 *
	 * @param project the project
	 * @param key     the key under which this goal is registered
	 * @param taxTreeGoal goal providing the taxonomy tree
	 * @param fromGenbank goal providing the assembly entries per tax id node
	 * @param fastaFilesGenbankDownloadGoal goal providing the downloaded Genbank FASTA files
	 * @param adapterFastaGoal goal naming and providing the adapter fasta files
	 * @param dependencies additional goal dependencies
	 */
	@SafeVarargs
	public AdditionalFastasGoal(P project, GoalKey key, ObjectGoal<TaxTree, P> taxTreeGoal,
			ObjectGoal<Map<TaxIdNode, List<AssemblyEntry>>, P> fromGenbank,
			FastaFilesGenbankDownloadGoal fastaFilesGenbankDownloadGoal, AdapterFastaGoal<P> adapterFastaGoal,
			Goal<P>... dependencies) {
		super(project, key, append(dependencies, taxTreeGoal, fromGenbank, fastaFilesGenbankDownloadGoal, adapterFastaGoal));
		this.taxTreeGoal = taxTreeGoal;
		this.fromGenbank = fromGenbank;
		this.fastaFilesGenbankDownloadGoal = fastaFilesGenbankDownloadGoal;
		this.adapterFastaGoal = adapterFastaGoal;
	}

	/**
	 * Returns whether the node is {@link #ADAPTER_NODE}, i.e. whether a file the result maps to it is
	 * an adapter file and not a genome.
	 *
	 * @param node the node a file is mapped to
	 * @return whether it marks an adapter file
	 */
	public static boolean isAdapterNode(TaxIdNode node) {
		return node == ADAPTER_NODE;
	}

	/**
	 * Returns the taxon a line of {@code additional.txt} defines with {@code id:parent} in place of the
	 * tax id, creating it under the parent if need be: the tax id
	 * {@value TaxTree#DEFINED_TAXID_PREFIX}{@code id}, of rank {@code NO_RANK} (see
	 * {@link TaxTree#definedNode}). Its files are entered there, as those of any other taxon.
	 *
	 * @param taxTree the taxonomy tree
	 * @param field   what the line has in place of the tax id, {@code id:parent}
	 * @return the taxon, or {@code null} if the parent is not in the taxonomy
	 */
	public static TaxIdNode definedNode(TaxTree taxTree, String field) {
		int colon = field.indexOf(':');
		TaxIdNode parent = taxTree.getNodeByTaxId(field.substring(colon + 1));
		return parent == null ? null : taxTree.definedNode(parent, field.substring(0, colon));
	}

	/**
	 * Returns the taxa the lines of an {@code additional.txt} define (see
	 * {@link #definedNode(TaxTree, String)}), creating them if need be.
	 *
	 * @param taxTree the taxonomy tree
	 * @param file    the file; none if it does not exist
	 * @return the taxa
	 * @throws IOException if reading fails
	 */
	public static List<TaxIdNode> definedNodes(TaxTree taxTree, File file) throws IOException {
		List<TaxIdNode> res = new ArrayList<>();
		if (file.exists()) {
			try (CSVParser parser = FORMAT
					.parse(new InputStreamReader(StreamProvider.getInputStreamForFile(file), StandardCharsets.UTF_8))) {
				for (CSVRecord record : parser) {
					String field = record.get(0);
					if (field.indexOf(':') >= 0) {
						TaxIdNode node = definedNode(taxTree, field);
						if (node != null) {
							res.add(node);
						}
					}
				}
			}
		}
		return res;
	}

	/**
	 * Handles a line of {@code additional.txt} in place of this goal, which then skips it. A subclass
	 * can give lines a meaning of their own this way, by what they have in place of the tax id. Called
	 * for every line but those of adapter files; returns {@code false} by default, so that the line is
	 * read as a tax id and a fasta or fastq file.
	 *
	 * @param taxTree    the taxonomy tree
	 * @param taxidField what the line has in place of the tax id
	 * @param path       the path of the file the line names
	 * @param res        the mapping of files to nodes made so far
	 * @return whether the line is handled
	 */
	protected boolean handleEntry(TaxTree taxTree, String taxidField, String path, Map<File, TaxIdNode> res) {
		return false;
	}

	/**
	 * Called once all lines of {@code additional.txt} are read, before the Genbank and adapter files
	 * are added to the mapping. A subclass that took lines over by {@link #handleEntry} can map their
	 * files here, to nodes it may add to the tree. Does nothing by default.
	 *
	 * @param taxTree the taxonomy tree
	 * @param res     the mapping of files to nodes made so far
	 */
	protected void entriesRead(TaxTree taxTree, Map<File, TaxIdNode> res) {
	}

	/**
	 * Creates a filter that decides which further <i>k</i>-mers a reader building a database leaves out,
	 * see {@link StoreKMerFilter}. Called once the goal is made, once per reader: each reader gets an
	 * instance of its own. None by default; a subclass that maps files of its own can filter their
	 * <i>k</i>-mers this way.
	 *
	 * @return a new filter, or {@code null} for none
	 */
	public StoreKMerFilter createStoreKMerFilter() {
		return null;
	}

	@Override
	protected void doMakeThis() {
		TaxTree taxTree = taxTreeGoal.get();
		Map<File, TaxIdNode> res = new HashMap<File, TaxIdNode>();
		File additonalEntryFile = getProject().getAdditionalFile();
		if (additonalEntryFile.exists()) {
			try (CSVParser parser = FORMAT
					.parse(new InputStreamReader(StreamProvider.getInputStreamForFile(additonalEntryFile), StandardCharsets.UTF_8))) {
				for (CSVRecord record : parser) {
					String taxid = record.get(0);
					String fastaFilePath = record.get(1);
					if (ADAPTER_KEY.equals(taxid)) {
						// Not a genome: an adapter file, see below.
						continue;
					}
					if (handleEntry(taxTree, taxid, fastaFilePath, res)) {
						continue;
					}
					TaxIdNode node = taxid.indexOf(':') >= 0 ? definedNode(taxTree, taxid) : taxTree.getNodeByTaxId(taxid);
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
		entriesRead(taxTree, res);
		for (TaxIdNode node : fromGenbank.get().keySet()) {
			for (AssemblyEntry entry : fromGenbank.get().get(node)) {
				File file = fastaFilesGenbankDownloadGoal.entryToFile(entry);
				res.put(file, node);
			}
		}

		// The adapter files: those adapterFastas names and those additional.txt names with 'adapter'
		// in place of the tax id. Their k-mers are to be left out of the database.
		for (String name : adapterFastaGoal.getAdapterFileNames()) {
			File file = getProject().fastaFileFromPath(name);
			if (file != null) {
				res.put(file, ADAPTER_NODE);
			} else if (getLogger().isWarnEnabled()) {
				getLogger().warn("Ignoring missing adapter file " + name + ".");
			}
		}
		set(res);
	}
}
