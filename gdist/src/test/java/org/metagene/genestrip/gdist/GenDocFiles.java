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
package org.metagene.genestrip.gdist;

import java.io.File;
import java.io.PrintStream;

import org.metagene.genestrip.AbstractGenDocFiles;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSMaker;
import org.metagene.genestrip.finertree.FTGoalKey;
import org.metagene.genestrip.make.GoalKey;

/**
 * The documentation of gdist: {@code ConfigParams.md}, {@code Goals.md} and the goal graph, written into
 * the module directory.
 */
// Rendered as a test because normally not needed - just for releases...
public class GenDocFiles extends AbstractGenDocFiles {
	@Override
	protected void printConfigParams(PrintStream ps) {
		GDistConfigKey.printMDConfigParamInfo(ps, null);
	}

	@Override
	protected void printGoals(PrintStream ps) {
		GDistGoalKey.printGoalInfo(ps);
	}

	@Override
	protected GSMaker<?> createMaker(GSCommon config) {
		return new GDistMaker<>(new GDistProject(config, "virus", null, null, null, null, null, null, null, null,
				null, false));
	}

	@Override
	protected boolean isOwnGoal(GoalKey key) {
		return key instanceof GDistGoalKey;
	}

	@Override
	protected boolean isUserGoal(GoalKey key) {
		return ((GDistGoalKey) key).isForUser();
	}

	// FT's setup goal as well: every gdist goal that matches depends on it.
	@Override
	protected boolean isOmittedGoal(GoalKey key) {
		return super.isOmittedGoal(key) || FTGoalKey.FTSETUP.equals(key);
	}

	// The data of the release are in the root of genestrip, there is no gdist/data.
	@Override
	protected File getBaseDir() {
		return new File(getProjectDir().getParentFile(), "data");
	}
}
