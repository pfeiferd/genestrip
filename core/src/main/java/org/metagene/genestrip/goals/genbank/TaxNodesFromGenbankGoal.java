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

import java.util.HashSet;
import java.util.Set;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSConfigKey.SeqType;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.tax.TaxNodeSelection;

/**
 * Produces the set of tax ids whose sequence data should additionally be fetched from GenBank: either all
 * requested nodes (non-RefSeq database) or those with too few RefSeq contigs under the configured limit.
 *
 * @param <P> the project type
 */
public class TaxNodesFromGenbankGoal<P extends GSProject> extends ObjectGoal<Set<TaxIdNode>, P> {
	private final ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal;
	private final ObjectGoal<TaxNodeSelection, P> taxNodesGoal;
	private final ObjectGoal<AccessionMap, P> accessionMapGoal;

	/**
	 * Creates the goal, wiring the categories, tax nodes and accession-map goals it reads.
	 *
	 * @param project the project
	 * @param key     the key under which this goal is registered
	 * @param categoriesGoal goal providing the selected RefSeq categories
	 * @param taxNodesGoal goal providing the requested tax id nodes
	 * @param accessionMapGoal goal providing the accession-to-tax-id map
	 * @param deps additional goal dependencies
	 */
	@SafeVarargs
	public TaxNodesFromGenbankGoal(P project, GoalKey key,
			ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
			ObjectGoal<TaxNodeSelection, P> taxNodesGoal,
			ObjectGoal<AccessionMap, P> accessionMapGoal, Goal<P>... deps) {
		super(project, key, Goal.append(deps, categoriesGoal, taxNodesGoal, accessionMapGoal));
		this.categoriesGoal = categoriesGoal;
		this.taxNodesGoal = taxNodesGoal;
		this.accessionMapGoal = accessionMapGoal;
	}

	@Override
	protected void doMakeThis() {
			boolean refSeqDB = booleanConfigValue(GSConfigKey.REF_SEQ_DB);
			Set<TaxIdNode> missingTaxIds = new HashSet<TaxIdNode>();
			if (!refSeqDB) {
				missingTaxIds.addAll(taxNodesGoal.get().getSelected());
			}
			else {
				// We only get Genomic data from genbank (so far) - so if just RNA is wanted, there is no need to access it.
				if (!SeqType.RNA.equals(configValue(GSConfigKey.SEQ_TYPE))) {
					AccessionMap accessionMap = accessionMapGoal.get();
					int limit = intConfigValue(GSConfigKey.REQ_SEQ_LIMIT_FOR_GENBANK);
					if (limit > 0) {
						Rank checkRank = (Rank) configValue(GSConfigKey.REQ_SEQ_LIMIT_FOR_GENBANK_RANK);
						for (TaxIdNode node : taxNodesGoal.get().getSelected()) {
							if (checkRank == null || checkRank.equals(node.getRank())) {
								if (node.getRefSeqContigs() < limit) {
									missingTaxIds.add(node);
								}
							}
						}
					}
				}
			}
			set(missingTaxIds);
	}
}