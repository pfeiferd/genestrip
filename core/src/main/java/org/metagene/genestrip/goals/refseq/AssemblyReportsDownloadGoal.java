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
package org.metagene.genestrip.goals.refseq;

import java.io.File;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.atomic.AtomicInteger;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.goals.GSFileDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AssemblyReports;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

import me.tongfei.progressbar.ProgressBar;

/**
 * Downloads NCBI's assembly report of every assembly {@link AssemblyMetadataGoal} needs, see
 * {@link AssemblyReports}. The reports are kept in the common RefSeq directory and shared by all
 * projects, and only the ones not there yet are fetched.
 * <p>
 * Needed are the assemblies of the project's taxa only: a project of one genus does not fetch the
 * reports of every complete bacterial genome. An assembly is wanted if its tax id in the summary, or
 * one of its ancestors, is selected and it is not excluded. One whose tax id the taxonomy does not know
 * is wanted as well: the summary may be newer than the taxonomy, and a report too many costs a few
 * kilobytes, while one too few loses the assembly. A reader of genomes beyond the project's taxa -
 * the topic rows of gdist, which read what the update reads - has the goal made for all taxa instead.
 * <p>
 * There are tens of thousands of them, each a few kilobytes, so they are fetched over HTTP several at a
 * time rather than one after the other. A report NCBI does not have is stored as
 * {@link AssemblyReports#MISSING_MARKER}, so that it is not asked for again on every run; its assembly
 * then counts as one whose sequences are not known. Any other failure ends the goal, so that an
 * incomplete set of reports is not taken for a complete one.
 *
 * @param <P> the project type
 */
public class AssemblyReportsDownloadGoal<P extends GSProject> extends GSFileDownloadGoal<P> {
	/** How many reports are fetched at a time: enough to hide the latency, few enough to be polite. */
	private static final int PARALLEL_DOWNLOADS = 6;

	private final ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal;
	private final ObjectGoal<TaxTree, P> taxTreeGoal;
	private final ObjectGoal<TaxNodeSelection, P> taxNodesGoal;
	private final boolean allTaxa;
	private final RefSeqRNumDownloadGoal<P> releaseGoal;
	private List<File> files;
	private Map<String, String> fileToDir;

	/**
	 * Creates the goal.
	 *
	 * @param project        the project
	 * @param key            the key under which this goal is registered
	 * @param categoriesGoal the goal providing the RefSeq categories, which decide the summary groups
	 * @param taxTreeGoal    the goal providing the taxonomy, to place the summary's tax ids
	 * @param taxNodesGoal   the goal providing the project's taxa, whose assemblies are the ones wanted
	 * @param allTaxa        whether the assemblies of all taxa are wanted instead
	 * @param releaseGoal    the goal providing the installed release and its assembly summary
	 * @param deps           further goals this goal depends on
	 */
	@SafeVarargs
	public AssemblyReportsDownloadGoal(P project, GoalKey key, ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
			ObjectGoal<TaxTree, P> taxTreeGoal, ObjectGoal<TaxNodeSelection, P> taxNodesGoal, boolean allTaxa,
			RefSeqRNumDownloadGoal<P> releaseGoal, Goal<P>... deps) {
		super(project, key, append(deps, categoriesGoal, taxTreeGoal, taxNodesGoal, releaseGoal));
		this.categoriesGoal = categoriesGoal;
		this.taxTreeGoal = taxTreeGoal;
		this.taxNodesGoal = taxNodesGoal;
		this.allTaxa = allTaxa;
		this.releaseGoal = releaseGoal;
	}

	/**
	 * Returns the assembly summary of the installed release, which says which reports are wanted. It is
	 * only there once this goal's dependencies are made.
	 *
	 * @return the summary file
	 */
	public File getSummaryFile() {
		return releaseGoal.getAssemblySummaryFile();
	}

	/**
	 * Returns the directory the reports are kept in.
	 *
	 * @param project the project
	 * @return the directory
	 */
	public static File getReportDir(GSProject project) {
		return new File(project.getCommon().getRefSeqDir(), AssemblyReports.DIR);
	}

	/**
	 * Returns the summary rows a report is wanted for: the levels {@code refseq.genomesOnly} needs, of the
	 * groups the project's categories cover, of the project's taxa unless all taxa are wanted.
	 *
	 * @return the rows
	 */
	public List<AssemblyReports.Entry> getEntries() {
		releaseGoal.make();
		File summary = releaseGoal.getAssemblySummaryFile();
		List<AssemblyReports.Entry> entries;
		try {
			entries = AssemblyReports.readSummary(summary,
					AssemblyMetadataGoal.admittedLevels(
							(GSConfigKey.GenomesOnly) configValue(GSConfigKey.GENOMES_ONLY)),
					AssemblyReports.summaryGroups(categoriesGoal.get()));
		} catch (IOException e) {
			throw new RuntimeException(e);
		}
		if (allTaxa) {
			return entries;
		}
		TaxNodeSelection selection = taxNodesGoal.get();
		if (selection.getSelected().isEmpty()) {
			return entries;
		}
		// Compared by tax id: the tree may have been read again since the selection was made, and its
		// nodes are then not the selection's.
		Set<String> selected = taxIds(selection.getSelected());
		Set<String> excluded = taxIds(selection.getExcluded());
		TaxTree taxTree = taxTreeGoal.get();
		List<AssemblyReports.Entry> wanted = new ArrayList<>();
		for (AssemblyReports.Entry entry : entries) {
			if (isWanted(taxTree.getNodeByTaxId(Integer.toString(entry.getTaxId())), selected, excluded)) {
				wanted.add(entry);
			}
		}
		if (getLogger().isInfoEnabled()) {
			getLogger().info("Assemblies of the project's taxa: " + wanted.size() + " of " + entries.size());
		}
		return wanted;
	}

	private static Set<String> taxIds(Set<TaxIdNode> nodes) {
		Set<String> ids = new HashSet<>();
		for (TaxIdNode node : nodes) {
			ids.add(node.getTaxId());
		}
		return ids;
	}

	// Whether the assembly of a taxon is one of the project's: the taxon or an ancestor is selected and
	// it is not excluded. A tax id the taxonomy does not know is kept, see the class comment.
	private static boolean isWanted(TaxIdNode node, Set<String> selected, Set<String> excluded) {
		if (node == null) {
			return true;
		}
		if (excluded.contains(node.getTaxId())) {
			return false;
		}
		for (TaxIdNode n = node; n != null; n = n.getParent()) {
			if (selected.contains(n.getTaxId())) {
				return true;
			}
		}
		return false;
	}

	@Override
	public List<File> getFiles() {
		if (files == null) {
			File dir = getReportDir(getProject());
			int baseURLLen = getHttpBaseURL().length();
			files = new ArrayList<>();
			fileToDir = new HashMap<>();
			for (AssemblyReports.Entry entry : getEntries()) {
				String path = entry.getFtpPath();
				if (path.length() > baseURLLen && path.startsWith(getHttpBaseURL())) {
					File file = new File(dir, entry.getReportFileName());
					files.add(file);
					fileToDir.put(file.getName(), path.substring(baseURLLen));
				}
			}
		}
		return files;
	}

	@Override
	protected String getFTPDir(File file) {
		return fileToDir.get(file.getName());
	}

	@Override
	protected void doMakeThis() {
		if (!isUseHttp()) {
			// The FTP client is one connection and cannot be shared; one report after the other then.
			super.doMakeThis();
			return;
		}
		getReportDir(getProject()).mkdirs();
		List<File> missing = new ArrayList<>();
		for (File file : getFiles()) {
			if (!isMade(file)) {
				missing.add(file);
			}
		}
		if (getLogger().isInfoEnabled()) {
			getLogger().info("Assembly reports wanted: " + getFiles().size() + ", to fetch: " + missing.size());
		}
		AtomicInteger notOnServer = new AtomicInteger();
		ExecutorService executor = Executors.newFixedThreadPool(PARALLEL_DOWNLOADS);
		try (ProgressBar pb = createProgressBar(missing.size())) {
			List<Future<?>> futures = new ArrayList<>();
			for (File file : missing) {
				futures.add(executor.submit(() -> {
					fetch(file, notOnServer);
					if (pb != null) {
						pb.step();
					}
					return null;
				}));
			}
			for (Future<?> f : futures) {
				f.get();
			}
		} catch (InterruptedException e) {
			Thread.currentThread().interrupt();
			throw new RuntimeException(e);
		} catch (java.util.concurrent.ExecutionException e) {
			throw new RuntimeException("Fetching the assembly reports failed", e.getCause());
		} finally {
			executor.shutdownNow();
		}
		if (getLogger().isInfoEnabled()) {
			getLogger().info("Assembly reports not on the server: " + notOnServer.get());
		}
	}

	/** The one-at-a-time path, taken over FTP, where a missing report is marked as well. */
	@Override
	protected void makeFile(File file) throws IOException {
		getReportDir(getProject()).mkdirs();
		try {
			super.makeFile(file);
		} catch (FileNotFoundException e) {
			Files.write(file.toPath(), (AssemblyReports.MISSING_MARKER + "\n").getBytes(StandardCharsets.US_ASCII));
		}
	}

	private void fetch(File file, AtomicInteger notOnServer) throws IOException {
		try {
			httpDownload(file);
		} catch (FileNotFoundException e) {
			notOnServer.incrementAndGet();
			Files.write(file.toPath(), (AssemblyReports.MISSING_MARKER + "\n").getBytes(StandardCharsets.US_ASCII));
		}
	}
}
