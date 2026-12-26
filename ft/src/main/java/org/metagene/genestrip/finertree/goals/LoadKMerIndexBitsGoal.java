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
package org.metagene.genestrip.finertree.goals;

import java.io.IOException;
import java.io.InputStream;
import java.io.ObjectInputStream;

import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.finertree.index.KMerIndexBits;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.FileGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

/**
 * Loads the k-mer index bits stored by {@link StoreKMerIndexBitsGoal}, or takes them from
 * {@link KMerIndexBitsGoal} if it has just made them.
 *
 * @param <P> the project type
 */
public class LoadKMerIndexBitsGoal<P extends FTProject> extends ObjectGoal<KMerIndexBits, P>
        implements Goal.LogHeapInfo {
    private final ObjectGoal<KMerIndexBits, P> indexGoal;
    private final FileGoal<P> storeGoal;

    /**
     * Creates the goal.
     *
     * @param project   the project
     * @param key       the key of the goal
     * @param indexGoal the goal making the bits
     * @param storeGoal the goal storing them
     * @param deps      further goals this goal depends on
     */
    @SafeVarargs
    public LoadKMerIndexBitsGoal(P project, GoalKey key, ObjectGoal<KMerIndexBits, P> indexGoal,
                                 FileGoal<P> storeGoal, Goal<P>... deps) {
        super(project, key, append(deps, indexGoal, storeGoal));
        this.indexGoal = indexGoal;
        this.storeGoal = storeGoal;
    }

    @Override
    protected void doMakeThis() {
        if (indexGoal.isMade()) {
            set(indexGoal.get());
            return;
        }
        try (InputStream is = StreamProvider.getInputStreamForFile(storeGoal.getFile());
             ObjectInputStream in = new ObjectInputStream(is)) {
            set((KMerIndexBits) in.readObject());
        } catch (IOException | ClassNotFoundException e) {
            throw new RuntimeException(e);
        }
    }
}
