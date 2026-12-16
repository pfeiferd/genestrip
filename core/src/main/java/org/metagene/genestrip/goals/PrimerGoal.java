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

import java.util.Set;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.fastqgen.KMerFastqGenerator;
import org.metagene.genestrip.fastqgen.PrimerFastqGenerator;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Writes primer candidates from the database: like {@link DB2FastqGoal}, with the same choice of tax ids
 * and one fastq file per tax id, but instead of all <i>k</i>-mers only the {@code primerCount} ones best
 * suited as PCR primers, see {@link PrimerFastqGenerator}.
 *
 * @param <P> the project type
 */
public class PrimerGoal<P extends GSProject> extends DB2FastqGoal<P> {
	/**
	 * Creates the goal.
	 *
	 * @param project      the project
	 * @param key          the key under which this goal is registered
	 * @param taxNodesGoal the goal supplying the set of taxonomy nodes
	 * @param storeGoal    the goal supplying the database
	 * @param deps         further goals this goal depends on
	 */
	@SafeVarargs
	public PrimerGoal(P project, GoalKey key, ObjectGoal<Set<SmallTaxIdNode>, P> taxNodesGoal,
			ObjectGoal<Database, P> storeGoal, Goal<P>... deps) {
		super(project, key, taxNodesGoal, storeGoal, deps);
	}

	@Override
	protected KMerFastqGenerator createGenerator(Database database) {
		return new PrimerFastqGenerator(database, intConfigValue(GSConfigKey.PRIMER_COUNT));
	}
}
