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
package org.metagene.genestrip.goals.refseq;

import java.io.File;
import java.io.IOException;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.GSProject.GSFileType;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.make.FileListGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

/**
 * Goal that saves the index Bloom filter ({@link ProbFilter}) to the project's index file.
 *
 * @param <P> the project type
 */
public class StoreIndexGoal<P extends GSProject> extends FileListGoal<P> {
    private final ObjectGoal<ProbFilter, P> indexGoal;

    /**
     * Creates the goal, wiring the index goal that supplies the Bloom filter to save.
     *
     * @param project the project this goal belongs to
     * @param key     the key under which this goal is registered
     * @param indexGoal the goal supplying the Bloom filter to save
     * @param deps additional goals this goal depends on
     */
    @SafeVarargs
    public StoreIndexGoal(P project, GoalKey key, ObjectGoal<ProbFilter, P> indexGoal,
                          Goal<P>... deps) {
        super(project, key, project.getOutputFile(key.getName(), GSFileType.FILTER, true),
                Goal.append(deps, indexGoal));
        this.indexGoal = indexGoal;
    }

    @Override
    protected void makeFile(File indexFile) throws IOException {
        ProbFilter index = indexGoal.get();
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Saving index " + indexFile + " ...");
        }
        index.save(indexFile);
    }
}