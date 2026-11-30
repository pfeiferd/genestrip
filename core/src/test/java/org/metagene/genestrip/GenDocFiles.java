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
package org.metagene.genestrip;

import java.io.File;
import java.io.PrintStream;

import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.match.ResultReporter;

/**
 * The documentation of core: {@code ConfigParams.md}, {@code Goals.md}, {@code CSVColumns.md} and the goal
 * graph, written into the root of genestrip.
 */
// Rendered as a test because normally not needed - just for releases...
public class GenDocFiles extends AbstractGenDocFiles {
	@Override
	protected void printConfigParams(PrintStream ps) {
		GSConfigKey.printMDConfigParamInfo(ps, null);
	}

	@Override
	protected void printGoals(PrintStream ps) {
		GSGoalKey.printGoalInfo(ps);
	}

	@Override
	protected void writeMoreDocFiles() {
		writeDocFile("CSVColumns.md", ResultReporter::printMDColumnInfo);
	}

	@Override
	protected GSMaker<?> createMaker(GSCommon config) {
		return new GSMaker<>(new GSProject(config, "human_virus", null, new String[0]));
	}

	@Override
	protected boolean isOwnGoal(GoalKey key) {
		return key instanceof GSGoalKey;
	}

	@Override
	protected boolean isUserGoal(GoalKey key) {
		return ((GSGoalKey) key).isForUser();
	}

	// The root of genestrip, as for the other tests of core.
	@Override
	protected File getProjectDir() {
		return APITest.getProjectDir();
	}

	@Override
	protected File getBaseDir() {
		return APITest.getBaseDir();
	}
}
