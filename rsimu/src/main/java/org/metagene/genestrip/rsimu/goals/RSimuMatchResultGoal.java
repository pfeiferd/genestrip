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

import java.util.ArrayList;
import java.util.Collection;
import java.util.List;
import java.util.Map;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.finertree.FTConfigKey;
import org.metagene.genestrip.gdist.goals.GDistMatchResultGoal;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.rsimu.match.HoldOutFilter;
import org.metagene.genestrip.rsimu.sim.SamplePlan;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;

/**
 * Matches the simulated samples as {@code gdmatch} does, each with the genomes its plan holds out
 * taken out of the database (see {@link HoldOutFilter}). A key that is no sample of the plan is matched
 * as {@code gdmatch} would match it.
 *
 * @param <P> the project type
 */
public class RSimuMatchResultGoal<P extends GSProject> extends GDistMatchResultGoal<P> {
    private final ObjectGoal<ProbFilter, P> kmerIndexGoal;
    private final ObjectGoal<SamplePlan, P> planGoal;
    // The k-mer index, once loaded.
    private ProbFilter index;

    /**
     * Creates the goal.
     *
     * @param project       the project
     * @param key           the goal key
     * @param fastqMapGoal  the goal of the fastq map of the samples
     * @param storeGoal     the goal loading the database
     * @param bundle        the execution context for matching
     * @param dataGoal      the goal loading the positions and the k-mers per part of the database
     * @param kmerIndexGoal the goal loading the k-mer index of FT on the database; asked for only when a
     *                      sample holds genomes out, so that it is loaded, and built if need be, then only
     * @param planGoal      the goal of the sample plan, which tells what is held out
     * @param deps          further goals this goal depends on
     */
    @SafeVarargs
    public RSimuMatchResultGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal,
                                ObjectGoal<Database, P> storeGoal, ExecutionContext bundle,
                                ObjectGoal<GDistData, P> dataGoal, ObjectGoal<ProbFilter, P> kmerIndexGoal,
                                ObjectGoal<SamplePlan, P> planGoal, Goal<P>... deps) {
        super(project, key, fastqMapGoal, storeGoal, bundle, dataGoal, Goal.append(deps, planGoal));
        this.kmerIndexGoal = kmerIndexGoal;
        this.planGoal = planGoal;
    }

    @Override
    protected KMerStore.LookupFilter<SmallTaxTree.SmallTaxIdNode> createLookupFilter(Database database, String key) {
        SamplePlan plan = planGoal.get();
        if (!plan.getSamples().contains(key)) {
            return super.createLookupFilter(database, key);
        }
        List<SmallTaxTree.SmallTaxIdNode> heldOut = new ArrayList<>();
        for (SamplePlan.Genome genome : plan.getGenomes(key, database.getTaxTree())) {
            if (genome.getLine().isHoldOut()) {
                heldOut.add(genome.getNode());
            }
        }
        if (heldOut.isEmpty()) {
            return null;
        }
        if (index == null) {
            index = kmerIndexGoal.get();
        }
        Collection<FTConfigKey.RefinementPosition> positions =
                (Collection<FTConfigKey.RefinementPosition>) configValue(FTConfigKey.REFINEMENT_POSITIONS);
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Sample " + key + ": holding out " + heldOut.size() + " genome nodes.");
        }
        return new HoldOutFilter(heldOut, index,
                node -> FTConfigKey.RefinementPosition.getMatchingNodeFor(node, positions) != null);
    }
}
