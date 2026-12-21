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

import java.io.IOException;
import java.util.HashSet;
import java.util.Set;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.TaxIdCollector;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;

/**
 * Produces the set of requested taxonomic nodes read from the project's tax-ids file, expanded with descendants
 * down to the configured rank and with the excluded nodes removed.
 *
 * @param <P> the project type
 */
public class TaxNodesGoal<P extends GSProject> extends ObjectGoal<TaxNodeSelection, P> {
	private final ObjectGoal<TaxTree, P> taxTreeGoal;

	/**
	 * Creates the goal wiring the tax tree goal whose nodes are selected.
	 *
	 * @param project the project this goal belongs to
	 * @param key     the key under which this goal is registered
	 * @param taxTreeGoal the goal supplying the taxonomy tree
	 * @param deps additional goals this goal depends on
	 */
	@SafeVarargs
	public TaxNodesGoal(P project, GoalKey key, ObjectGoal<TaxTree, P> taxTreeGoal,
			Goal<P>... deps) {
		super(project, key, Goal.append(deps, taxTreeGoal));
		this.taxTreeGoal = taxTreeGoal;
	}

	/**
	 * Returns the goal supplying the taxonomy tree.
	 *
	 * @return the tax tree goal
	 */
	public ObjectGoal<TaxTree, P> getTaxTreeGoal() {
		return taxTreeGoal;
	}

	@Override
	protected void doMakeThis() {
		try {
			TaxIdCollector taxIdCollector = new TaxIdCollector(taxTreeGoal.get());
			Set<TaxIdNode> excludes = new HashSet<TaxIdNode>();
			Set<TaxIdNode> taxIdNodes = taxIdCollector.readFromFile(getProject().getTaxIdsFile(), excludes);
			if (getLogger().isDebugEnabled()) {
				getLogger().debug("Requested tax ids: " + taxIdNodes);
				getLogger().debug("Excluded tax ids: " + excludes);
			}
			// The two sides are not completed alike. An inclusion stops at the configured rank, since
			// that is how far the taxonomy was asked to be followed; an exclusion reaches all the way
			// down, because leaving a branch out has to mean the whole branch. Subtracting afterwards
			// rather than skipping while descending is what makes the order of the lines in the file
			// irrelevant and an exclusion that no inclusion covers simply do nothing.
			// The two sides are not completed alike. An inclusion stops at the configured rank, since
			// that is how far the taxonomy was asked to be followed; an exclusion reaches all the way
			// down, because leaving a branch out has to mean the whole branch. Subtracting afterwards
			// rather than skipping while descending is what makes the order of the lines in the file
			// irrelevant and an exclusion that no inclusion covers simply do nothing.
			Set<TaxIdNode> excludedTaxNodes = taxIdCollector.withDescendants(excludes, null);
			taxIdNodes = taxIdCollector.withDescendants(taxIdNodes,
					(Rank) configValue(GSConfigKey.RANK_COMPLETION_DEPTH));
			// The taxa additional.txt defines are made here already, so that they are in the tree before
			// anything reads it, and they are requested: their files are there to be entered.
			taxIdNodes.addAll(AdditionalFastasGoal.definedNodes(taxTreeGoal.get(), getProject().getAdditionalFile()));
			taxIdNodes.removeAll(excludedTaxNodes);
			if (getLogger().isDebugEnabled()) {
				getLogger().debug("Number of completed tax ids: " + taxIdNodes.size());
			}
			
			set(new TaxNodeSelection(taxIdNodes, excludedTaxNodes));
		} catch (IOException e) {
			throw new RuntimeException(e);
		}
	}
}
