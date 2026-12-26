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

import java.io.File;
import java.io.IOException;
import java.io.ObjectOutputStream;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.finertree.FTProject;
import org.metagene.genestrip.finertree.index.KMerIndexBits;
import org.metagene.genestrip.io.StreamProvider;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

/**
 * Stores the k-mer index bits of {@link KMerIndexBitsGoal}, as {@link StoreKMerIndexGoal} stores the Bloom
 * filter.
 *
 * @param <P> the project type
 */
public class StoreKMerIndexBitsGoal<P extends FTProject> extends FileListGoal<P> {
    private final ObjectGoal<KMerIndexBits, P> indexGoal;

    /**
     * Creates the goal.
     *
     * @param project   the project
     * @param key       the key of the goal
     * @param indexGoal the goal making the bits
     * @param deps      further goals this goal depends on
     */
    @SafeVarargs
    public StoreKMerIndexBitsGoal(P project, GoalKey key, ObjectGoal<KMerIndexBits, P> indexGoal,
                                  Goal<P>... deps) {
        super(project, key, project.getOutputFile(key.getName(), GSProject.GSFileType.FILTER, true),
                Goal.append(deps, indexGoal));
        this.indexGoal = indexGoal;
    }

    @Override
    protected void makeFile(File file) {
        try (ObjectOutputStream out = new ObjectOutputStream(StreamProvider.getOutputStreamForFile(file))) {
            if (getLogger().isInfoEnabled()) {
                getLogger().info("Saving k-mer index bits " + file + " ...");
            }
            out.writeObject(indexGoal.get());
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
    }
}
