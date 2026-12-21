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

import java.util.LinkedHashSet;
import java.util.Map;
import java.util.Set;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.goals.GDistMatchResultGoal;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.rsimu.sim.SamplePlan;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;

/**
 * Matches the simulated samples as {@code gdmatch} does, each with the genomes its plan holds out
 * taken out of the database (see {@link org.metagene.genestrip.gdist.match.HoldOutFilter}). A key that
 * is no sample of the plan is matched with {@code gd.holdOut}, as {@code gdmatch} would.
 *
 * @param <P> the project type
 */
public class RSimuMatchResultGoal<P extends GSProject> extends GDistMatchResultGoal<P> {
    private final RSimuSamplesGoal<P> samplesGoal;

    /**
     * Creates the goal.
     *
     * @param project       the project
     * @param key           the goal key
     * @param fastqMapGoal  the goal of the fastq map of the samples
     * @param storeGoal     the goal loading the database
     * @param bundle        the execution context for matching
     * @param dataGoal      the goal loading the positions and the k-mers per part of the database
     * @param kmerIndexGoal the goal loading the k-mer index of FT on the database
     * @param samplesGoal   the goal drawing the samples, whose plan tells what is held out
     * @param deps          further goals this goal depends on
     */
    @SafeVarargs
    public RSimuMatchResultGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal,
                                ObjectGoal<Database, P> storeGoal, ExecutionContext bundle,
                                ObjectGoal<GDistData, P> dataGoal, ObjectGoal<ProbFilter, P> kmerIndexGoal,
                                RSimuSamplesGoal<P> samplesGoal, Goal<P>... deps) {
        super(project, key, fastqMapGoal, storeGoal, bundle, dataGoal, kmerIndexGoal, Goal.append(deps, samplesGoal));
        this.samplesGoal = samplesGoal;
    }

    @Override
    protected KMerStore.LookupFilter<SmallTaxTree.SmallTaxIdNode> createLookupFilter(Database database, String key) {
        SamplePlan plan = samplesGoal.getPlan();
        if (!plan.getSamples().contains(key)) {
            return super.createLookupFilter(database, key);
        }
        Set<String> heldOut = new LinkedHashSet<>();
        for (SamplePlan.Genome genome : plan.getGenomes(key, database.getTaxTree())) {
            if (genome.getLine().isHoldOut()) {
                heldOut.add(genome.getNode().getTaxId());
            }
        }
        return createHoldOutFilter(database, String.join(",", heldOut));
    }
}
