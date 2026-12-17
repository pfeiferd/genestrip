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
import java.util.LinkedHashMap;
import java.util.Map;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

/**
 * Reduces a fastq map to the keys whose CSV file of a match goal is still missing, so that the
 * matching goal behind it matches only these. The match goal itself keeps the full map: it lists a file
 * per key and asks for results only where a file is missing.
 *
 * @param <P> the project type
 */
public class MissingMatchesFastqMapGoal<P extends GSProject> extends ObjectGoal<Map<String, StreamingResourceStream>, P> {
	private final GoalKey matchGoalKey;
	private final ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal;

	/**
	 * Creates the goal.
	 *
	 * @param project      the project
	 * @param key          the key under which this goal is registered
	 * @param matchGoalKey the key of the match goal whose CSV files are checked
	 * @param fastqMapGoal the goal providing the full fastq map
	 * @param deps         additional goal dependencies
	 */
	@SafeVarargs
	public MissingMatchesFastqMapGoal(P project, GoalKey key, GoalKey matchGoalKey,
			ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal, Goal<P>... deps) {
		super(project, key, append(deps, fastqMapGoal));
		this.matchGoalKey = matchGoalKey;
		this.fastqMapGoal = fastqMapGoal;
	}

	@Override
	protected void doMakeThis() {
		Map<String, StreamingResourceStream> full = fastqMapGoal.get();
		// Linked hash map to keep the order of the keys as entered.
		Map<String, StreamingResourceStream> map = new LinkedHashMap<>();
		for (Map.Entry<String, StreamingResourceStream> entry : full.entrySet()) {
			if (!isMatchMade(getProject().getMatchFile(matchGoalKey, entry.getKey()))) {
				map.put(entry.getKey(), entry.getValue());
			}
		}
		set(map);
		if (getLogger().isInfoEnabled()) {
			getLogger().info("Keys to match for " + matchGoalKey.getName() + ": " + map.size() + " of " + full.size()
					+ (map.size() < full.size() ? ", the others have their CSV file" : "") + ".");
		}
	}

	/**
	 * Returns whether the CSV file of a key is there, as the match goal sees it: an empty file is
	 * deleted and written anew by that goal.
	 *
	 * @param file the CSV file of a key
	 * @return whether the key needs no matching
	 */
	protected boolean isMatchMade(File file) {
		return file.exists() && file.length() > 0;
	}
}
