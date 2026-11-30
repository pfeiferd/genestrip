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
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

import java.io.File;
import java.io.IOException;
import java.util.Collections;
import java.util.List;

/**
 * Adds the positions to an existing database file as the entry {@link GDistDBFile#ENTRY}. Made once
 * the file has the entry; cleaning removes the entry and leaves the database itself alone.
 *
 * @param <P> the project type
 */
public class StoreGDistGoal<P extends GSProject> extends FileGoal<P> {
    private final File dbFile;
    private final ObjectGoal<GDistPositions, P> positionsGoal;

    /**
     * Creates the goal.
     *
     * @param project       the project
     * @param key           the goal key
     * @param dbFileGoal    the goal that stores the database; its file is the one extended, unless the
     *                      project names a database file of its own. It is no dependency: cleaning this
     *                      goal would delete the database with it. A missing database is built when the
     *                      positions are computed, which loads it.
     * @param positionsGoal the goal computing the positions
     * @param deps          further goals this goal depends on
     */
    @SafeVarargs
    public StoreGDistGoal(P project, GoalKey key, FileGoal<P> dbFileGoal, ObjectGoal<GDistPositions, P> positionsGoal,
                          Goal<P>... deps) {
        // The positions goal is no dependency either: it is only asked for when the entry is missing, and
        // a dependency would read all genomes on every run.
        super(project, key, deps);
        this.dbFile = project.getDBPath() == null ? dbFileGoal.getFile() : new File(project.getDBPath());
        this.positionsGoal = positionsGoal;
    }

    @Override
    public List<File> getFiles() {
        return Collections.singletonList(dbFile);
    }

    @Override
    protected boolean isMade(File file) {
        try {
            return GDistDBFile.hasPositions(file);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }

    @Override
    protected void makeFile(File file) throws IOException {
        GDistPositions positions = positionsGoal.get();
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Adding the positions to " + file);
        }
        GDistDBFile.write(file, positions);
        // Releases the positions. dump() also interrupts this thread, which must not stay behind: the
        // next write of a database file would fail on it with a ClosedByInterruptException.
        boolean interrupted = Thread.currentThread().isInterrupted();
        positionsGoal.dump();
        if (!interrupted) {
            Thread.interrupted();
        }
    }

    @Override
    protected void doCleanThis() {
        try {
            if (GDistDBFile.hasPositions(dbFile)) {
                GDistDBFile.write(dbFile, null);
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
