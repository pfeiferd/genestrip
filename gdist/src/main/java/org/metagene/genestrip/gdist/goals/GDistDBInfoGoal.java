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
package org.metagene.genestrip.gdist.goals;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.match.GDistReporter;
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
        GDistReporter reporter = new GDistReporter(intConfigValue(GDistConfigKey.GD_RHO_PARTS));
        reporter.setSources(dataGoal.get().getSources());
        return reporter;
    }
}
