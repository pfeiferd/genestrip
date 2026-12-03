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
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

import java.io.File;
import java.io.IOException;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Adds what the pass of gdist computed to an existing database file: the positions as the entry
 * {@link GDistDBFile#ENTRY} with the k-mers per part as {@link GDistDBFile#PARTS_ENTRY} and the nodes the
 * genomes are from as {@link GDistDBFile#SOURCES_ENTRY} if
 * {@code gd.positions} is on, the rows of the topic model as {@link GDistDBFile#ROWS_ENTRY} if
 * {@code gd.topicRows} is on. Made once the file has the entries asked for; with both off there is
 * nothing to make. Cleaning removes the entries and leaves the database itself alone.
 *
 * @param <P> the project type
 */
public class StoreGDistGoal<P extends GSProject> extends FileGoal<P> {
    private final File dbFile;
    private final ObjectGoal<GDistData, P> computeGoal;
    private final boolean positionsOn;
    private final boolean rowsOn;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the goal key
     * @param dbFileGoal  the goal that stores the database; its file is the one extended, unless the
     *                    project names a database file of its own. It is no dependency: cleaning this
     *                    goal would delete the database with it. A missing database is built when the
     *                    pass loads it.
     * @param computeGoal the pass computing what is to be added
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public StoreGDistGoal(P project, GoalKey key, FileGoal<P> dbFileGoal, ObjectGoal<GDistData, P> computeGoal,
                          Goal<P>... deps) {
        // The pass is no dependency either: it is only asked for when an entry is missing, and a
        // dependency would read all genomes on every run.
        super(project, key, deps);
        this.dbFile = project.getDBPath() == null ? dbFileGoal.getFile() : new File(project.getDBPath());
        this.computeGoal = computeGoal;
        positionsOn = project.booleanConfigValue(GDistConfigKey.GD_POSITIONS);
        rowsOn = project.booleanConfigValue(GDistConfigKey.GD_TOPIC_ROWS);
    }

    @Override
    public List<File> getFiles() {
        return Collections.singletonList(dbFile);
    }

    @Override
    protected boolean isMade(File file) {
        try {
            return (!positionsOn || (GDistDBFile.has(file, GDistDBFile.ENTRY)
                    && GDistDBFile.has(file, GDistDBFile.PARTS_ENTRY)))
                    && (!rowsOn || GDistDBFile.has(file, GDistDBFile.ROWS_ENTRY));
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    @Override
    protected void makeFile(File file) throws IOException {
        GDistData data = computeGoal.get();
        Map<String, Object> entries = new HashMap<>();
        if (positionsOn) {
            entries.put(GDistDBFile.ENTRY, data.getPositions());
            entries.put(GDistDBFile.PARTS_ENTRY, data.getKMersPerPart());
            entries.put(GDistDBFile.SOURCES_ENTRY, data.getSources());
        }
        if (rowsOn) {
            entries.put(GDistDBFile.ROWS_ENTRY, data.getTopicRows());
        }
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Adding " + entries.keySet() + " to " + file);
        }
        GDistDBFile.writeEntries(file, entries);
        // Releases the data. dump() also interrupts this thread, which must not stay behind: the next
        // write of a database file would fail on it with a ClosedByInterruptException.
        boolean interrupted = Thread.currentThread().isInterrupted();
        computeGoal.dump();
        if (!interrupted) {
            Thread.interrupted();
        }
    }

    @Override
    protected void doCleanThis() {
        try {
            Map<String, Object> entries = new HashMap<>();
            for (String entry : new String[] { GDistDBFile.ENTRY, GDistDBFile.PARTS_ENTRY,
                    GDistDBFile.SOURCES_ENTRY, GDistDBFile.ROWS_ENTRY }) {
                if (GDistDBFile.has(dbFile, entry)) {
                    entries.put(entry, null);
                }
            }
            if (!entries.isEmpty()) {
                GDistDBFile.writeEntries(dbFile, entries);
            }
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    @Override
    public boolean isAllowTransitiveClean() {
        return false;
    }
}
