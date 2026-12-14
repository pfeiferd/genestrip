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
import java.io.IOException;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSConfigKey.SeqType;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyQuality;
import org.metagene.genestrip.io.StreamingFileResource;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionFileProcessor;
import org.metagene.genestrip.refseq.AccessionTrie;
import org.metagene.genestrip.refseq.AssemblyInfo;
import org.metagene.genestrip.refseq.AssemblyReports;
import org.metagene.genestrip.refseq.GenomeKeyTrie;
import org.metagene.genestrip.refseq.RefSeqCategory;

import it.unimi.dsi.fastutil.ints.Int2IntMap;
import it.unimi.dsi.fastutil.ints.Int2IntMaps;
import it.unimi.dsi.fastutil.ints.Int2IntOpenHashMap;
import it.unimi.dsi.fastutil.ints.IntOpenHashSet;
import it.unimi.dsi.fastutil.ints.IntSet;
import it.unimi.dsi.fastutil.ints.IntSets;

/**
 * Provides what NCBI knows about the assemblies a database is built from: for every sequence of an
 * assembly at an admitted level, the key of that assembly, its level and whether it is the species'
 * reference genome.
 * <p>
 * The accession catalog names sequences and carries no assembly accession, so nothing in it says
 * whether a sequence belongs to a finished genome or to a draft. The assembly summary says so per
 * assembly, and the assembly reports {@link AssemblyReportsDownloadGoal} fetches say which sequences
 * each assembly consists of; this goal joins the two (see {@link AssemblyReports}). Every sequence of
 * an assembly is filed under one key, that of the first sequence its report lists, so that a caller
 * can both tell which sequences to keep and count assemblies rather than the replicons they consist
 * of.
 * <p>
 * One pass over the catalog then establishes which of these assemblies the release actually carries,
 * and under which tax id: the summary is often a little newer than the release, and a genome limit
 * that held places for assemblies the release does not have would leave them empty.
 * <p>
 * It is an object goal and so is made only when something asks for it: a build that needs neither a
 * filter by level nor a preference among genomes reads neither the summary nor the reports.
 *
 * @param <P> the type of the project this goal belongs to.
 */
public class AssemblyMetadataGoal<P extends GSProject> extends ObjectGoal<AccessionTrie<AssemblyInfo>, P> {
	private final RefSeqCatalogDownloadGoal catalogGoal;
	private final ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal;
	private final AssemblyReportsDownloadGoal<P> reportsGoal;
	/** The complete assemblies the release carries, per catalog tax id, each assembly counted once. */
	private Int2IntOpenHashMap completePerTaxId;
	/** The catalog tax ids of the complete assemblies in the release marked as reference genome. */
	private IntOpenHashSet completeReferenceTaxIds;
	/** The catalog tax ids of all assemblies in the release marked as reference genome, at any admitted level. */
	private IntOpenHashSet referenceTaxIds;

	/**
	 * Creates the goal, wiring the catalog, categories and assembly-report goals it reads.
	 *
	 * @param project        the project
	 * @param key            the key under which this goal is registered
	 * @param categoriesGoal goal providing the selected RefSeq categories
	 * @param catalogGoal    goal providing the downloaded RefSeq catalog
	 * @param reportsGoal    goal providing the assembly reports
	 * @param deps           additional goal dependencies
	 */
	@SafeVarargs
	public AssemblyMetadataGoal(P project, GoalKey key, ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
			RefSeqCatalogDownloadGoal catalogGoal, AssemblyReportsDownloadGoal<P> reportsGoal, Goal<P>... deps) {
		super(project, key, Goal.append(deps, categoriesGoal, catalogGoal, reportsGoal));
		this.categoriesGoal = categoriesGoal;
		this.catalogGoal = catalogGoal;
		this.reportsGoal = reportsGoal;
	}

	/**
	 * Returns the assembly levels whose sequences the goal files, for a value of
	 * {@code refseq.genomesOnly}. Complete assemblies always, because whether a genome is complete is
	 * what a consumer asks even when nothing is being filtered. Chromosome-level ones only where the
	 * filter admits that level or looks for reference genomes, which may be chromosome-level; a draft
	 * reference is recognised by its WGS prefix instead (see {@code ReferenceGenomes}).
	 *
	 * @param genomesOnly the value of {@code refseq.genomesOnly}
	 * @return the levels
	 */
	public static Set<AssemblyQuality> admittedLevels(GSConfigKey.GenomesOnly genomesOnly) {
		return genomesOnly == GSConfigKey.GenomesOnly.CHROMOSOME || genomesOnly == GSConfigKey.GenomesOnly.REF_ONLY
				|| genomesOnly == GSConfigKey.GenomesOnly.COMPLETE_OR_REF ? AssemblyInfo.COMPLETE_OR_CHROMOSOME
						: AssemblyInfo.COMPLETE_ONLY;
	}

	/**
	 * Returns the assembly summary of the installed release, the one the goal reads. It is only there
	 * once the goal's dependencies are made, so a caller that merely wants to know whether there is one
	 * can test it without having anything fetched.
	 *
	 * @return the summary file
	 */
	public File getSummaryFile() {
		return reportsGoal.getSummaryFile();
	}

	/**
	 * Returns what is known about the assembly the given accession belongs to, or {@code null} where
	 * it belongs to none the goal files. The goal is made if it has not been already, so this may be
	 * called without calling {@link #get()} first.
	 * <p>
	 * The accession is given as it appears in the catalog or in a FASTA header, version suffix and
	 * all -- {@code NC_001911.1}. Deriving the key the assemblies are filed under is this method's
	 * job, and it is not a trivial one: the version is cut, and a whole-genome shotgun accession is
	 * cut back to its project prefix so that the contigs of one draft share a key.
	 * <p>
	 * A {@code null} answer is <em>not</em> the same as saying the genome is incomplete. It happens
	 * for a draft, for an assembly whose report NCBI does not have, and for an accession that is not
	 * genomic at all. A caller selecting the genomes that may carry a topology should treat
	 * {@code null} as "not established as complete" and not as "established as not complete".
	 *
	 * @param target the buffer holding the accession
	 * @param start the start offset of the accession
	 * @param end the end offset of the accession
	 * @return what is known about the assembly, or {@code null}
	 */
	public AssemblyInfo getAssemblyInfo(byte[] target, int start, int end) {
		int keyEnd = start + GenomeKeyTrie.genomeKeyLength(target, start, end);
		return get().get(target, start, keyEnd);
	}

	/**
	 * Returns what is known about the assembly the given accession belongs to, or {@code null}. See
	 * {@link #getAssemblyInfo(byte[], int, int)} for what {@code null} means.
	 * <p>
	 * This makes a byte array per call and is meant for asking about one accession. Code walking a
	 * whole database should use the byte-array form against a buffer it already has, as the goals in
	 * this package do.
	 *
	 * @param accession the accession, e.g. {@code NC_001911.1}
	 * @return what is known about the assembly, or {@code null}
	 */
	public AssemblyInfo getAssemblyInfo(String accession) {
		byte[] target = new byte[accession.length()];
		for (int i = 0; i < target.length; i++) {
			target[i] = (byte) accession.charAt(i);
		}
		return getAssemblyInfo(target, 0, target.length);
	}

	/**
	 * Returns how many complete assemblies the release carries per tax id, as the catalog states it for
	 * their sequences, each assembly counted once. This is what the genome limit of
	 * {@code refseq.preferComplete} holds places back for, so it counts what the limit will see arrive:
	 * the assemblies whose sequences are in the release, not all those the summary lists.
	 *
	 * @return the counts per tax id, unmodifiable
	 */
	public Int2IntMap getCompleteAssembliesPerTaxId() {
		get();
		return Int2IntMaps.unmodifiable(completePerTaxId);
	}

	/**
	 * Returns the tax ids, as the catalog states them, of the complete assemblies in the release that
	 * are marked as reference genome.
	 *
	 * @return the tax ids, unmodifiable
	 */
	public IntSet getTaxIdsWithCompleteReference() {
		get();
		return IntSets.unmodifiable(completeReferenceTaxIds);
	}

	/**
	 * Returns the tax ids, as the catalog states them, of the assemblies in the release that are marked
	 * as reference genome, at any level the goal files - complete, or chromosome-level as well where
	 * {@code refseq.genomesOnly} asks for that level. A draft is filed by none and so in none of these.
	 *
	 * @return the tax ids, unmodifiable
	 */
	public IntSet getTaxIdsWithReference() {
		get();
		return IntSets.unmodifiable(referenceTaxIds);
	}

	@Override
	protected void doMakeThis() {
		final AccessionTrie<AssemblyInfo> filed = new AccessionTrie<AssemblyInfo>();
		File reportDir = AssemblyReportsDownloadGoal.getReportDir(getProject());
		int assemblies = 0, withoutReport = 0, sequences = 0, conflicts = 0;
		try {
			for (AssemblyReports.Entry entry : reportsGoal.getEntries()) {
				assemblies++;
				List<String> accessions = AssemblyReports
						.readRefSeqAccessions(new File(reportDir, entry.getReportFileName()));
				if (accessions.isEmpty()) {
					withoutReport++;
					continue;
				}
				byte[] first = accessions.get(0).getBytes();
				AssemblyInfo info = new AssemblyInfo(
						java.util.Arrays.copyOf(first, GenomeKeyTrie.genomeKeyLength(first, 0, first.length)),
						entry.getLevel(), entry.isReference());
				for (String accession : accessions) {
					byte[] a = accession.getBytes();
					int keyEnd = GenomeKeyTrie.genomeKeyLength(a, 0, a.length);
					// One sequence, one assembly. Should two reports claim the same key - two versions
					// of a shotgun project share its prefix - the first keeps it.
					if (filed.get(a, 0, keyEnd) == null) {
						filed.set(a, 0, keyEnd, info);
						sequences++;
					} else if (filed.get(a, 0, keyEnd) != info) {
						conflicts++;
					}
				}
			}
		} catch (IOException e) {
			throw new RuntimeException(e);
		}

		// Which of the filed assemblies the release carries, and under which tax id.
		final Map<AssemblyInfo, Boolean> inRelease = new IdentityHashMap<>();
		final Int2IntOpenHashMap completeCounts = new Int2IntOpenHashMap();
		final IntOpenHashSet completeReferences = new IntOpenHashSet();
		final IntOpenHashSet references = new IntOpenHashSet();
		final int[] rows = new int[2]; // genomic rows seen, and of them filed
		AccessionFileProcessor processor = new AccessionFileProcessor(categoriesGoal.get(),
				(SeqType) configValue(GSConfigKey.SEQ_TYPE),
				(List<GSConfigKey.RefSeqStatus>) configValue(GSConfigKey.RES_SEQ_STATUS)) {
			@Override
			protected void handleEntry(byte[] target, int taxIdEnd, int accessionStart, int accessionEnd) {
				if (!isGenomicAccession(target, accessionStart)) {
					return;
				}
				rows[0]++;
				int keyEnd = accessionStart + GenomeKeyTrie.genomeKeyLength(target, accessionStart, accessionEnd);
				AssemblyInfo info = filed.get(target, accessionStart, keyEnd);
				if (info == null) {
					return;
				}
				rows[1]++;
				if (inRelease.put(info, Boolean.TRUE) == null) {
					int taxId = (int) parseLength(target, 0, taxIdEnd);
					if (info.isReference()) {
						references.add(taxId);
					}
					if (info.isComplete()) {
						completeCounts.addTo(taxId, 1);
						if (info.isReference()) {
							completeReferences.add(taxId);
						}
					}
				}
			}

			@Override
			protected boolean isProgressBar() {
				return booleanConfigValue(GSConfigKey.PROGRESS_BAR);
			}

			@Override
			protected String getProgressBarTaskName() {
				return getKey().getName();
			}
		};
		processor.processCatalog(new StreamingFileResource(catalogGoal.getCatalogFile()));
		if (getLogger().isInfoEnabled()) {
			getLogger().info("Assemblies at the admitted levels: " + assemblies + ", without a report: "
					+ withoutReport + ", in the release: " + inRelease.size());
			getLogger().info("Sequences filed: " + sequences + ", claimed twice: " + conflicts);
			getLogger().info("Genomic catalog rows seen: " + rows[0] + ", of them filed: " + rows[1]);
		}
		completePerTaxId = completeCounts;
		completeReferenceTaxIds = completeReferences;
		referenceTaxIds = references;
		set(filed);
	}
}
