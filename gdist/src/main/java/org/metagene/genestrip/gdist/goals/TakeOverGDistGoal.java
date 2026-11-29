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
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;

import java.io.File;
import java.io.IOException;

/**
 * The positions for the FT database: those of the database of Genestrip, taken from its file if it
 * holds them already, computed on it otherwise.
 * <p>
 * The FT update does not rebuild the k-mer store, it only changes the values of k-mers in place, so a
 * k-mer has the same store index in both databases. A k-mer the update moves off a data node keeps its
 * position but is not counted, since only k-mers at data and genome nodes are. Both stores must hold
 * the same number of k-mers.
 *
 * @param <P> the project type
 */
public class TakeOverGDistGoal<P extends GSProject> extends ObjectGoal<GDistPositions, P> {
    private final File dbFile;
    private final ObjectGoal<Database, P> ftDBGoal;
    private final ObjectGoal<GDistPositions, P> computeGoal;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the goal key
     * @param dbFile      the file of the database of Genestrip
     * @param ftDBGoal    the goal loading the FT database
     * @param computeGoal the goal computing the positions on the database of Genestrip, asked only if
     *                    its file holds none
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public TakeOverGDistGoal(P project, GoalKey key, File dbFile, ObjectGoal<Database, P> ftDBGoal,
                             ObjectGoal<GDistPositions, P> computeGoal, Goal<P>... deps) {
        super(project, key, Goal.append(deps, ftDBGoal));
        this.dbFile = dbFile;
        this.ftDBGoal = ftDBGoal;
        this.computeGoal = computeGoal;
    }

    @Override
    protected void doMakeThis() {
        GDistPositions positions;
        try {
            positions = GDistDBFile.hasPositions(dbFile) ? GDistDBFile.read(dbFile) : null;
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
        if (positions != null) {
            if (getLogger().isInfoEnabled()) {
                getLogger().info("Taking over the positions of " + dbFile);
            }
        } else {
            positions = computeGoal.get();
        }
        long entries = ftDBGoal.get().convertKMerStore().getEntries();
        if (positions.getEntries() != entries) {
            throw new IllegalStateException("The positions of the database of Genestrip are for "
                    + positions.getEntries() + " k-mers, the FT database has " + entries
                    + ": it was not built from this database.");
        }
        set(positions);
    }
}
