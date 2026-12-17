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
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

import java.io.IOException;

/**
 * Loads the positions and the k-mers per part from the database file, adding them first if the file
 * has none. The rows of the topic model are not loaded: matching does not need them. A file written
 * before the k-mers per part were stored has only the positions; the k-mers per part are then
 * {@code null}, and the match counts them itself.
 *
 * @param <P> the project type
 */
public class LoadGDistGoal<P extends GSProject> extends ObjectGoal<GDistData, P> {
    private final StoreGDistGoal<P> storeGoal;

    /**
     * Creates the goal.
     *
     * @param project   the project
     * @param key       the key of the goal
     * @param storeGoal the goal that adds the positions to the database file
     * @param deps      further goals this goal depends on
     */
    @SafeVarargs
    public LoadGDistGoal(P project, GoalKey key, StoreGDistGoal<P> storeGoal, Goal<P>... deps) {
        super(project, key, Goal.append(deps, storeGoal));
        this.storeGoal = storeGoal;
    }

    @Override
    protected void doMakeThis() {
        try {
            GDistData data = GDistDBFile.readData(storeGoal.getFile(), true, false);
            if (data.getPositions() == null) {
                throw new IllegalStateException("No positions in " + storeGoal.getFile()
                        + (booleanConfigValue(GDistConfigKey.GD_POSITIONS)
                        ? "" : ": gd.positions is off"));
            }
            set(data);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }
}
