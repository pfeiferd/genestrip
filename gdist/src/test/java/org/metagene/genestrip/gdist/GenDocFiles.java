/*
 * Software: genestrip, module gdist
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.gdist;

import java.io.File;
import java.io.PrintStream;

import org.metagene.genestrip.AbstractGenDocFiles;
import org.metagene.genestrip.GSCommon;
import org.metagene.genestrip.GSMaker;
import org.metagene.genestrip.finertree.FTGoalKey;
import org.metagene.genestrip.gdist.match.GDistReporter;
import org.metagene.genestrip.gdist.match.NodeSplit;
import org.metagene.genestrip.make.GoalKey;

/**
 * The documentation of gdist: {@code ConfigParams.md}, {@code Goals.md}, {@code CSVColumns.md} and the goal
 * graph, written into the module directory.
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

	// The columns of gdmatch: those of match and the ones gdist adds.
	@Override
	protected void writeMoreDocFiles() {
		writeDocFile("CSVColumns.md", new GDistReporter(1, new NodeSplit(0.95))::printColumnInfo);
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
