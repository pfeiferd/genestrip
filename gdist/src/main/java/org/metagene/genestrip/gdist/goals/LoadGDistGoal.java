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
