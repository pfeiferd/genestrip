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
import java.nio.charset.StandardCharsets;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;

import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.GSGoalKey;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.ResultReporter;
import org.metagene.genestrip.store.Database;

/**
 * Writes a human-readable report about the database (via {@link ResultReporter}) to the project's DB-info file.
 *
 * @param <P> the project type
 */
public class DBInfoGoal<P extends GSProject> extends FileListGoal<P> {
    private final ObjectGoal<Database, P> storeGoal;

    /**
     * Creates the goal writing to the final DB-info file.
     *
     * @param project the project type
     * @param storeGoal the goal supplying the database to report on
     * @param deps the additional goals this goal depends on
     */
    @SafeVarargs
    public DBInfoGoal(P project, ObjectGoal<Database, P> storeGoal, Goal<P>... deps) {
        this(false, project, storeGoal, deps);
    }

    /**
     * Creates the goal writing the database report.
     *
     * @param temp if {@code true}, writes to the temporary DB-info file instead of the final one.
     * @param project the project type
     * @param storeGoal the goal supplying the database to report on
     * @param deps the additional goals this goal depends on
     */
    @SafeVarargs
    public DBInfoGoal(boolean temp, P project, ObjectGoal<Database, P> storeGoal, Goal<P>... deps) {
        this(project, temp ? GSGoalKey.TEMP_DBINFO : GSGoalKey.DBINFO, temp ? project.getTempDBInfoFile() : project.getDBInfoFile(),
                storeGoal, deps);
    }

    /**
     * Creates the goal writing the database report to the given file under the given key, for a
     * subclass that reports more (see {@link #createReporter()}).
     *
     * @param project   the project
     * @param key       the goal key
     * @param file      the file to write
     * @param storeGoal the goal supplying the database to report on
     * @param deps      the additional goals this goal depends on
     */
    @SafeVarargs
    protected DBInfoGoal(P project, GoalKey key, File file, ObjectGoal<Database, P> storeGoal, Goal<P>... deps) {
        super(project, key, file, Goal.append(deps, storeGoal));
        this.storeGoal = storeGoal;
    }

    /**
     * Creates the reporter that writes the report.
     *
     * @return the reporter
     */
    protected ResultReporter createReporter() {
        return new ResultReporter();
    }

    @Override
    protected void makeFile(File file) throws IOException {
        Database wrapper = storeGoal.get();
        try (PrintStream out = new PrintStream(StreamProvider.getOutputStreamForFile(file), false, StandardCharsets.UTF_8)) {
            createReporter().printStoreInfo(wrapper, out,
                    booleanConfigValue(GSConfigKey.DB_INFO_WITH_DISTANCE));
        }
    }
}
