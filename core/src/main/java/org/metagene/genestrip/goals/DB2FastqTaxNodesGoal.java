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

import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Set;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Produces the set of database tax id nodes to generate FASTQ files for: all nodes that actually occur in the
 * store, optionally intersected with the configured tax ids (a trailing {@code +} also selects descendants).
 *
 * @param <P> the project type
 */
public class DB2FastqTaxNodesGoal<P extends GSProject> extends ObjectGoal<Set<SmallTaxIdNode>, P> {
	private final ObjectGoal<Database, P> storeGoal;

	/**
	 * Creates the goal for the given project and store goal.
	 *
	 * @param project the project this goal belongs to.
	 * @param key     the key under which this goal is registered
	 * @param storeGoal the goal providing the database whose stored tax id nodes are used.
	 * @param deps the goals this goal depends on.
	 */
	@SafeVarargs
	public DB2FastqTaxNodesGoal(P project, GoalKey key,
			ObjectGoal<Database, P> storeGoal, Goal<P>... deps) {
		super(project, key, Goal.append(deps, storeGoal));
		this.storeGoal = storeGoal;
	}

	@Override
	protected void doMakeThis() {
		Set<SmallTaxIdNode> taxIdNodes;
		KMerStore<String> store = storeGoal.get().getKmerStore();
		SmallTaxTree taxTree = storeGoal.get().getTaxTree();

		Set<SmallTaxIdNode> storedNodes = new HashSet<SmallTaxIdNode>();
		Iterator<String> it = store.getValues();
		while (it.hasNext()) {
			String storeId = it.next();
			if (storeId != null) {
				SmallTaxIdNode node = taxTree.getNodeByTaxId(storeId);
				if (node != null) {
					storedNodes.add(node);
				}
			}
		}

		List<String> taxidList = (List<String>)getProject().configValue(GSConfigKey.TAX_IDS);
		if (taxidList != null && !taxidList.isEmpty()) {
			String[] taxids = taxidList.toArray(new String[taxidList.size()]);
			boolean[] withDescs = new boolean[taxids.length];
			for (int i = 0; i < taxids.length; i++) {
				if (taxids[i].endsWith("+")) {
					taxids[i] = taxids[i].substring(0, taxids[i].length() - 1);
					withDescs[i] = true;
				}
			}

			taxIdNodes = asNodesWithDescs(taxTree, taxids, withDescs);
			taxIdNodes.retainAll(storedNodes);
		}
		else {
			taxIdNodes = storedNodes;
		}
		if (getLogger().isDebugEnabled()) {
			getLogger().debug("Requested tax ids: " + taxIdNodes);
		}
		set(taxIdNodes);
	}

	/**
	 * Resolves the given tax ids to their store nodes, additionally including all descendant nodes for every id
	 * whose corresponding {@code withDescs} flag is set.
	 *
	 * @param taxTree the tax tree used to resolve tax ids to nodes.
	 * @param taxids the tax ids to resolve.
	 * @param withDescs per-id flags indicating whether to also include the descendants of that id.
	 * @return the set of resolved nodes, including descendants where requested.
	 */
	public Set<SmallTaxIdNode> asNodesWithDescs(SmallTaxTree taxTree, String[] taxids, boolean[] withDescs) {
		Set<SmallTaxIdNode> res = new HashSet<SmallTaxIdNode>();
		for (int i = 0; i < taxids.length; i++) {
			SmallTaxIdNode node = taxTree.getNodeByTaxId(taxids[i]);
			if (node != null) {
				res.add(node);
				if (withDescs[i]) {
					completeFilterlist(res, node);
				}
			}
		}

		return res;
	}

	private void completeFilterlist(Set<SmallTaxIdNode> filter, SmallTaxIdNode node) {
		if (node != null) {
			filter.add(node);
			SmallTaxIdNode[] subNodes = node.getSubNodes();
			if (subNodes != null) {
				for (SmallTaxIdNode subNode : subNodes) {
					completeFilterlist(filter, subNode);
				}
			}
		}
	}	
}
