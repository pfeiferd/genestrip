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
package org.metagene.genestrip.gdist.goals;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.match.GDistReporter;
import org.metagene.genestrip.gdist.match.ReadErrorModel;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.goals.DBInfoGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.ResultReporter;
import org.metagene.genestrip.store.Database;

import java.io.File;

/**
 * Writes the database information of {@code dbinfo} with one more column at the end,
 * {@value GDistReporter#SOURCE_COLUMN}: for a node the genome distribution is measured at, the tax id of
 * the node its genome is from, as {@code gddb} stored it.
 *
 * @param <P> the project type
 */
public class GDistDBInfoGoal<P extends GSProject> extends DBInfoGoal<P> {
    private final ObjectGoal<GDistData, P> dataGoal;

    /**
     * Creates the goal.
     *
     * @param project   the project
     * @param key       the goal key
     * @param file      the file to write
     * @param storeGoal the goal loading the database
     * @param dataGoal  the goal loading what gdist stored in its file
     * @param deps      further goals this goal depends on
     */
    @SafeVarargs
    public GDistDBInfoGoal(P project, GoalKey key, File file, ObjectGoal<Database, P> storeGoal,
                           ObjectGoal<GDistData, P> dataGoal, Goal<P>... deps) {
        super(project, key, file, storeGoal, Goal.append(deps, dataGoal));
        this.dataGoal = dataGoal;
    }

    @Override
    protected ResultReporter createReporter() {
        GDistReporter reporter = new GDistReporter(intConfigValue(GDistConfigKey.GD_RHO_PARTS),
                new ReadErrorModel(doubleConfigValue(GDistConfigKey.GD_CONSISTENCY_MIN),
                        doubleConfigValue(GDistConfigKey.GD_RHO_MIN),
                        doubleConfigValue(GDistConfigKey.GD_CONSISTENCY_CONFIDENCE)));
        reporter.setSources(dataGoal.get().getSources());
        return reporter;
    }
}
