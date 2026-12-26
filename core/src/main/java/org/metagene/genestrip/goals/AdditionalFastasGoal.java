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

import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyEntry;
import org.metagene.genestrip.goals.genbank.FastaFilesGenbankDownloadGoal;
import org.metagene.genestrip.goals.refseq.FillSizeGoal;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.IsolateKMerFilter;
import org.metagene.genestrip.refseq.StoreKMerFilter;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.tax.TaxTree;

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
	/** The format of {@code additional.txt}: blank-separated fields, {@code #} for comments. */
	public static final CSVFormat FORMAT = CSVFormat.DEFAULT.builder().setQuote(null).setCommentMarker('#')
			.setDelimiter(' ').setRecordSeparator('\n').build();

	private final ObjectGoal<TaxTree, P> taxTreeGoal;
	// Per node of isolates, its isolates by id, in the order of their first line.
	private final Map<TaxIdNode, Map<String, TaxIdNode>> isolates = new HashMap<>();
	// The files of the isolate lines.
	private final Set<File> isolateFiles = new HashSet<>();
	// The goal whose estimates of the distinct k-mers per FASTQ file size the filter of the isolate files.
	private ObjectGoal<FillSizeGoal.KMerCounts, P> fillSizeGoal;
	private final ObjectGoal<Map<TaxIdNode, List<AssemblyEntry>>, P> fromGenbank;
	private final FastaFilesGenbankDownloadGoal fastaFilesGenbankDownloadGoal;
	private final AdapterFastaGoal<P> adapterFastaGoal;

	/**
	 * What a line of {@code additional.txt} has in place of the tax id to name an adapter file rather
	 * than a genome, and the tax id of {@link #ADAPTER_NODE}.
	 */
	public static final String ADAPTER_KEY = "adapter";

	/**
	 * What separates the id of an isolate from the tax id of its hook in a line {@code <id>?<taxid> <file>}
	 * (see {@link #isolateEntry}).
	 */
	public static final char ISOLATE_MARK = '?';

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
	 * tax id, creating it under the parent and hooking it into the tree if need be: the tax id
	 * {@value TaxTree#DEFINED_TAXID_PREFIX}{@code id}, of rank {@code NO_RANK} (see
	 * {@link TaxTree#definedNode}). Its files are entered there, as those of any other taxon; the taxon
	 * counts as selected whatever {@code taxids.txt} says.
	 *
	 * @param taxTree the taxonomy tree
	 * @param field   what the line has in place of the tax id, {@code id:parent}
	 * @return the taxon, or {@code null} if the parent is not in the taxonomy
	 */
	protected TaxIdNode definedNode(TaxTree taxTree, String field) {
		int colon = field.indexOf(':');
		TaxIdNode parent = taxTree.getNodeByTaxId(field.substring(colon + 1));
		return parent == null ? null : taxTree.definedNode(parent, field.substring(0, colon));
	}

	/**
	 * Sets the goal whose estimates of the distinct k-mers per FASTQ file size the filter against
	 * sequencing errors in isolate reads. No dependency: {@code fillsize} depends on this goal.
	 *
	 * @param fillSizeGoal the goal
	 */
	public void setFillSizeGoal(ObjectGoal<FillSizeGoal.KMerCounts, P> fillSizeGoal) {
		this.fillSizeGoal = fillSizeGoal;
	}

	/**
	 * Hooks in the isolate of a line {@code <id>?<taxid> <file>}: an isolate's reads or sequence, to be
	 * hooked in below the taxon {@code <taxid>}, the hook. Below the hook comes one node for its isolates,
	 * the defined taxon {@value TaxTree#DEFINED_TAXID_PREFIX}{@code <taxid>} of rank
	 * {@link Rank#ISOLATES}, and below it one {@code GENOME} node per isolate, named by its id.
	 * Lines with the same id below the same hook are one isolate, for instance the two files of paired
	 * reads; without an id, each file is an isolate of its own.
	 * <p>
	 * The update puts the k-mers all isolates share with a genome elsewhere below the hook, a reference
	 * genome for instance, at the hook, and the other k-mers shared by isolates at the node of the
	 * isolates, which FT refines. The tax ids depend only on the hook and the order of the lines, so that
	 * every process gets the same nodes; their prefix has the files read whatever {@code taxids.txt}
	 * selects. The k-mers of an isolate's FASTQ files are filtered against sequencing errors, see
	 * {@link #createStoreKMerFilter()}.
	 *
	 * @param taxTree the taxonomy tree
	 * @param field   what the line has in place of the tax id, {@code <id>?<taxid>}
	 * @param path    the path of the file
	 * @param res     the mapping of files to nodes made so far
	 */
	protected void isolateEntry(TaxTree taxTree, String field, String path, Map<File, TaxIdNode> res) {
		int mark = field.indexOf(ISOLATE_MARK);
		File file = getProject().fastaFileFromPath(path);
		if (file == null) {
			if (getLogger().isWarnEnabled()) {
				getLogger().warn("Ignoring missing isolate file " + path + ".");
			}
			return;
		}
		TaxIdNode hook = taxTree.getNodeByTaxId(field.substring(mark + 1));
		if (hook == null) {
			if (getLogger().isWarnEnabled()) {
				getLogger().warn("Unknown hook taxid in additional file (omitting the isolate file): " + field);
			}
			return;
		}
		String id = mark == 0 ? file.getName() : field.substring(0, mark);
		TaxIdNode node = taxTree.definedNode(hook, hook.getTaxId(), Rank.ISOLATES,
				"isolates below " + (hook.getName() == null ? hook.getTaxId() : hook.getName()));
		Map<String, TaxIdNode> atNode = isolates.computeIfAbsent(node, x -> new HashMap<>());
		TaxIdNode leaf = atNode.get(id);
		if (leaf == null) {
			String taxId = node.getTaxId() + "0" + (atNode.size() + 1);
			TaxIdNode other = taxTree.getNodeByTaxId(taxId);
			if (other != null && other.getParent() != node) {
				throw new IllegalStateException("The tax id " + taxId + " for the isolate " + id + " is taken.");
			}
			leaf = taxTree.artificialNode(node, id, Rank.GENOME, counter -> taxId);
			atNode.put(id, leaf);
		}
		res.put(file, leaf);
		isolateFiles.add(file);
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
		// The isolate files are known once this goal is made, and a pass may ask before it has needed the
		// mapping itself: a process that runs the update only creates its readers first.
		get();
		if (isolateFiles.isEmpty()) {
			return null;
		}
		return new IsolateKMerFilter(isolateFiles, isolateFilterCapacity(),
				doubleConfigValue(GSConfigKey.ISOLATE_FILTER_FPP));
	}

	/**
	 * Returns the distinct k-mers of the largest isolate file, which size the filter of
	 * {@link #createStoreKMerFilter()}. They come from {@code fillsize}. As {@code fillsize} is dropped once
	 * {@code tempindex} is made, and a process may run the update only, they are kept in a file next to the
	 * database, {@code <project>_isolatefilter.csv}, which holds as long as it lists exactly the isolate
	 * files.
	 *
	 * @return the number
	 */
	protected synchronized long isolateFilterCapacity() {
		try {
			File file = getIsolateFilterFile();
			Map<File, Long> sizes = readIsolateSizes(file);
			Set<File> absolute = new HashSet<>();
			for (File f : isolateFiles) {
				absolute.add(f.getAbsoluteFile());
			}
			if (!sizes.keySet().equals(absolute)) {
				if (fillSizeGoal == null) {
					throw new IllegalStateException("No goal to size the filter of the isolate files.");
				}
				sizes = new HashMap<>();
				Map<File, Long> perFastq = fillSizeGoal.get().getDistinctPerFastq();
				for (File f : isolateFiles) {
					Long n = perFastq.get(f);
					sizes.put(f.getAbsoluteFile(), n == null ? 0L : n);
				}
				writeIsolateSizes(file, sizes);
			}
			long max = 0;
			for (long n : sizes.values()) {
				max = Math.max(max, n);
			}
			return max;
		} catch (IOException e) {
			throw new RuntimeException(e);
		}
	}

	/**
	 * Returns the file keeping the sizes of the isolate files, next to the database.
	 *
	 * @return the file
	 */
	protected File getIsolateFilterFile() {
		return new File(getProject().getDBFile().getParentFile(), getProject().getName() + "_isolatefilter.csv");
	}

	/**
	 * Returns the distinct k-mers of each FASTQ file of an isolate line that {@code fillsize} estimated,
	 * sequencing errors included, as kept next to the database; empty before the database is built.
	 *
	 * @return the estimates by the absolute file
	 * @throws IOException if the file of the estimates cannot be read
	 */
	public Map<File, Long> getIsolateSizes() throws IOException {
		return readIsolateSizes(getIsolateFilterFile());
	}

	private Map<File, Long> readIsolateSizes(File file) throws IOException {
		Map<File, Long> res = new HashMap<>();
		if (file.exists()) {
			for (String line : Files.readAllLines(file.toPath(), StandardCharsets.UTF_8)) {
				int sep = line.lastIndexOf(';');
				if (sep > 0 && !line.startsWith("file;")) {
					res.put(new File(line.substring(0, sep)), Long.parseLong(line.substring(sep + 1).trim()));
				}
			}
		}
		return res;
	}

	private void writeIsolateSizes(File file, Map<File, Long> sizes) throws IOException {
		StringBuilder b = new StringBuilder("file;distinct kmers\n");
		for (Map.Entry<File, Long> e : sizes.entrySet()) {
			b.append(e.getKey().getPath()).append(';').append(e.getValue()).append('\n');
		}
		Files.write(file.toPath(), b.toString().getBytes(StandardCharsets.UTF_8));
	}

	@Override
	protected void doMakeThis() {
		TaxTree taxTree = taxTreeGoal.get();
		isolates.clear();
		isolateFiles.clear();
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
					if (taxid.indexOf(ISOLATE_MARK) >= 0) {
						isolateEntry(taxTree, taxid, fastaFilePath, res);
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
