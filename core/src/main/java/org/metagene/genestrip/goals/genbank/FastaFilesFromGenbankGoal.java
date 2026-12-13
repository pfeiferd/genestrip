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
package org.metagene.genestrip.goals.genbank;

import java.io.IOException;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.genbank.AssemblySummaryReader;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyQuality;
import org.metagene.genestrip.genbank.AssemblySummaryReader.AssemblyEntry;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

/**
 * Produces, per tax id, the GenBank assembly entries whose fasta files should additionally be downloaded,
 * selected by the configured quality filter and capped at the configured maximum (keeping the best quality).
 *
 * @param <P> the project type
 */
public class FastaFilesFromGenbankGoal<P extends GSProject> extends ObjectGoal<Map<TaxIdNode, List<AssemblyEntry>>, P> {
	private final FileGoal<P> assemblyGoal;
	private final ObjectGoal<TaxTree, P> taxTreeGoal;
	private final ObjectGoal<Set<TaxIdNode>, P> taxidsFromGenbankGoal;
	private final List<AssemblyQuality> fastaQualities;
	private final int maxFromGenbank;
	private final boolean refGenOnly;
	private final boolean preferReference;
	private final boolean preferComplete;

	/**
	 * Creates the goal, wiring the tax tree, assembly-summary and Genbank tax id goals it uses to
	 * select the fasta files to download from Genbank.
	 *
	 * @param project the project type
	 * @param key     the key under which this goal is registered
	 * @param taxTreeGoal the goal providing the taxonomy tree
	 * @param assemblyGoal the goal providing the assembly-summary file
	 * @param taxidsFromGenbankGoal the goal providing the tax ids to fetch from Genbank
	 */
	@SuppressWarnings("unchecked")
	public FastaFilesFromGenbankGoal(P project, GoalKey key, ObjectGoal<TaxTree, P> taxTreeGoal,
			FileGoal<P> assemblyGoal, ObjectGoal<Set<TaxIdNode>, P> taxidsFromGenbankGoal) {
		super(project, key, taxTreeGoal, taxidsFromGenbankGoal, assemblyGoal);
		this.assemblyGoal = assemblyGoal;
		this.taxTreeGoal = taxTreeGoal;
		this.taxidsFromGenbankGoal = taxidsFromGenbankGoal;
		this.fastaQualities = (List<AssemblyQuality>) configValue(GSConfigKey.FASTA_QUALITIES);
		this.maxFromGenbank = intConfigValue(GSConfigKey.MAX_FROM_GENBANK);
		this.refGenOnly = booleanConfigValue(GSConfigKey.REF_GEN_ONLY);
		this.preferReference = booleanConfigValue(GSConfigKey.GENBANK_PREFER_REFERENCE);
		this.preferComplete = booleanConfigValue(GSConfigKey.GENBANK_PREFER_COMPLETE);
	}

	/**
	 * Treats the assembly-summary download as a weak dependency, so it is only made on demand within
	 * {@link #doMakeThis()}.
	 */
	public boolean isWeakDependency(Goal<P> toGoal) {
		if (toGoal == assemblyGoal) {
			return true;
		}
		return super.isWeakDependency(toGoal);
	}

	@Override
	protected void doMakeThis() {
		if (taxidsFromGenbankGoal.get().isEmpty()) {
			set(Collections.emptyMap());
		}
		else {
			try {
				if (getLogger().isDebugEnabled()) {
					getLogger().debug(
							"Tax ids used for additional fasta downloads from genbank: " + taxidsFromGenbankGoal.get());
				}
				// Optimization: Download the assembly summary file only if necessary.
				assemblyGoal.make();

				AssemblySummaryReader assemblySummaryReader = new AssemblySummaryReader(
						getProject().getCommon().getGenbankDir(), true, taxTreeGoal.get());
				int[] nEntriesTotal = new int[1];
				Map<TaxIdNode, List<AssemblyEntry>> entries = assemblySummaryReader.getRelevantEntries(
						taxidsFromGenbankGoal.get(), fastaQualities, refGenOnly, false, nEntriesTotal);
				if (getLogger().isTraceEnabled()) {
					int sum = 0;
					for (TaxIdNode node : entries.keySet()) {
						sum += entries.get(node).size();
					}
					getLogger().trace("Potentially relevant entries: " + sum);
				}

				// Reduce the number of entries to maxFromGenbank, keeping the ones the two preferences put
				// first. Sorted with the least wanted first and taken off the front, which is what this did
				// before the preferences were keys of their own, so that their defaults select as before.
				// With neither preference there is nothing to order, and the first ones listed are kept.
				Comparator<AssemblyEntry> leastWantedFirst = leastWantedFirst(preferReference, preferComplete);
				for (TaxIdNode node : entries.keySet()) {
					List<AssemblyEntry> list = entries.get(node);
					if (maxFromGenbank > 0 && list.size() > maxFromGenbank) {
						if (leastWantedFirst == null) {
							list.subList(maxFromGenbank, list.size()).clear();
						} else {
							Collections.sort(list, leastWantedFirst);
							while (list.size() > maxFromGenbank) {
								list.remove(0);
							}
						}
					}
				}

				if (getLogger().isTraceEnabled()) {
					int sum = 0;
					for (TaxIdNode node : entries.keySet()) {
						sum += entries.get(node).size();
					}
					getLogger().trace("Entries selected for download: " + sum);
					getLogger().trace("Total number of entries in assembly summary file: " + nEntriesTotal[0]);
				}
				set(entries);
			} catch (IOException e) {
				throw new RuntimeException(e);
			}
		}
	}

	/**
	 * Returns the order in which entries are given up when {@code genbank.maxPerTaxid} has to drop
	 * some, the least wanted first: under {@code genbank.preferReference} the reference genome last,
	 * and under {@code genbank.preferComplete} the better quality level later. Returns {@code null}
	 * where neither preference is set.
	 *
	 * @param preferReference whether the reference genome is kept first
	 * @param preferComplete  whether the better quality levels are kept first
	 * @return the comparator, or {@code null}
	 */
	static Comparator<AssemblyEntry> leastWantedFirst(boolean preferReference, boolean preferComplete) {
		if (!preferReference && !preferComplete) {
			return null;
		}
		return new Comparator<AssemblyEntry>() {
			@Override
			public int compare(AssemblyEntry o1, AssemblyEntry o2) {
				if (preferReference && o1.isReference() != o2.isReference()) {
					return o1.isReference() ? 1 : -1;
				}
				// A lower quality has a higher ordinal and comes first.
				return preferComplete ? o2.getQuality().ordinal() - o1.getQuality().ordinal() : 0;
			}
		};
	}
}
