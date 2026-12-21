/*
 * Software: genestrip, module rsimu
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.rsimu.goals;

import java.util.LinkedHashMap;
import java.util.Map;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.io.StreamingFileResource;
import org.metagene.genestrip.io.StreamingResourceListStream;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;

/**
 * The fastq map of the simulated samples: per sample of the plan, its FASTQ file of
 * {@link RSimuSamplesGoal}, keyed by the sample's name.
 *
 * @param <P> the project type
 */
public class RSimuFastqMapGoal<P extends GSProject> extends ObjectGoal<Map<String, StreamingResourceStream>, P> {
    private final RSimuSamplesGoal<P> samplesGoal;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the goal key
     * @param samplesGoal the goal drawing the samples
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public RSimuFastqMapGoal(P project, GoalKey key, RSimuSamplesGoal<P> samplesGoal, Goal<P>... deps) {
        super(project, key, Goal.append(deps, samplesGoal));
        this.samplesGoal = samplesGoal;
    }

    @Override
    protected void doMakeThis() {
        Map<String, StreamingResourceStream> map = new LinkedHashMap<>();
        for (String sample : samplesGoal.getPlan().getSamples()) {
            map.put(sample, new StreamingResourceListStream(new StreamingFileResource(samplesGoal.getFastqFile(sample))));
        }
        set(map);
    }
}
