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
import org.metagene.genestrip.gdist.match.GDistCounter;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.finertree.index.BloomChildIndex;
import org.metagene.genestrip.finertree.index.ChildIndex;
import org.metagene.genestrip.finertree.index.KMerIndexBits;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.rsimu.RSimuConfigKey;
import org.metagene.genestrip.rsimu.match.HoldOut;
import org.metagene.genestrip.rsimu.match.HoldOutCarriers;
import org.metagene.genestrip.rsimu.match.HoldOutFilter;
import org.metagene.genestrip.rsimu.sim.SamplePlan;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;

/**
 * Matches the simulated samples as {@code gdmatch} does, each with the genomes its plan holds out
 * taken out of the database (see {@link HoldOutFilter}). With {@link RSimuConfigKey#RS_HOLD_OUT_EXACT}
 * the genome distribution is measured as on the database built without them too (see {@link HoldOut}).
 * A key that is no sample of the plan is matched
 * as {@code gdmatch} would match it.
 *
 * @param <P> the project type
 */
public class RSimuMatchResultGoal<P extends GSProject> extends GDistMatchResultGoal<P> {
    private final ObjectGoal<ProbFilter, P> kmerIndexGoal;
    private final ObjectGoal<KMerIndexBits, P> kmerIndexBitsGoal;
    private final ObjectGoal<HoldOutCarriers, P> carriersGoal;
    private final ObjectGoal<SamplePlan, P> planGoal;
    // The k-mer index, once loaded: the Bloom filter or the bits.
    private ChildIndex index;
    // The hold-out of the key being matched, with the exact filter; read by the matcher threads.
    private volatile HoldOut holdOut;

    /**
     * Creates the goal.
     *
     * @param project       the project
     * @param key           the goal key
     * @param fastqMapGoal  the goal of the fastq map of the samples
     * @param storeGoal     the goal loading the database
     * @param bundle        the execution context for matching
     * @param dataGoal      the goal loading the positions and the k-mers per part of the database
     * @param kmerIndexGoal the goal loading the k-mer index of FT on the database, asked for without
     *                      {@link RSimuConfigKey#RS_HOLD_OUT_EXACT}
     * @param kmerIndexBitsGoal the same for the index as bit vectors, asked for instead with
     *                      {@code ft.kmerIndexBits}
     * @param carriersGoal  the goal of the carriers of the held-out k-mers, asked for with
     *                      {@link RSimuConfigKey#RS_HOLD_OUT_EXACT}
     * @param planGoal      the goal of the sample plan, which tells what is held out
     * @param deps          further goals this goal depends on
     */
    @SafeVarargs
    public RSimuMatchResultGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal,
                                ObjectGoal<Database, P> storeGoal, ExecutionContext bundle,
                                ObjectGoal<GDistData, P> dataGoal, ObjectGoal<ProbFilter, P> kmerIndexGoal,
                                ObjectGoal<KMerIndexBits, P> kmerIndexBitsGoal,
                                ObjectGoal<HoldOutCarriers, P> carriersGoal, ObjectGoal<SamplePlan, P> planGoal,
                                Goal<P>... deps) {
        super(project, key, fastqMapGoal, storeGoal, bundle, dataGoal, Goal.append(deps, planGoal));
        this.kmerIndexGoal = kmerIndexGoal;
        this.kmerIndexBitsGoal = kmerIndexBitsGoal;
        this.carriersGoal = carriersGoal;
        this.planGoal = planGoal;
    }

    // What the filter of a sample needs is made before matching starts. An object goal is made when it is
    // first asked for, and asked for from within the matching it would read files with the threads the
    // matcher then holds, and wait for them forever.
    @Override
    protected void doMakeThis() {
        boolean holdsOut = false;
        SamplePlan plan = planGoal.get();
        for (String sample : plan.getSamples()) {
            for (SamplePlan.Line line : plan.getLines(sample)) {
                holdsOut |= line.isHoldOut();
            }
        }
        if (holdsOut) {
            if (booleanConfigValue(RSimuConfigKey.RS_HOLD_OUT_EXACT)) {
                carriersGoal.get();
            } else {
                kmerIndex();
            }
        }
        super.doMakeThis();
    }

    // A moved k-mer counts in the part it has where it lies then.
    @Override
    protected GDistCounter createCounter(GDistPositions positions, SmallTaxTree taxTree, Rank rank,
                                         Map<String, String> sources) {
        return new GDistCounter(positions, taxTree, rank, sources) {
            @Override
            protected int part(long storeIndex) {
                int stored = super.part(storeIndex);
                HoldOut h = holdOut;
                return h == null ? stored : h.getPart(storeIndex, stored);
            }
        };
    }

    @Override
    protected long getDbKMers(Database database, String key, String taxid) {
        long stored = super.getDbKMers(database, key, taxid);
        HoldOut h = holdOut;
        return h == null ? stored : h.getDbKMers(taxid, stored);
    }

    @Override
    protected long[] expectedFor(String taxid) {
        long[] stored = super.expectedFor(taxid);
        HoldOut h = holdOut;
        return h == null ? stored : h.getExpected(taxid, stored);
    }

    @Override
    protected KMerStore.LookupFilter<SmallTaxTree.SmallTaxIdNode> createLookupFilter(Database database, String key) {
        holdOut = null;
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
        if (booleanConfigValue(RSimuConfigKey.RS_HOLD_OUT_EXACT)) {
            if (getLogger().isInfoEnabled()) {
                getLogger().info("Sample " + key + ": holding out " + heldOut.size() + " genome nodes, by their carriers.");
            }
            holdOut = carriersGoal.get().holdOut(heldOut, getPositions(), getRank());
            return holdOut.getFilter();
        }
        if (index == null) {
            index = kmerIndex();
        }
        Collection<FTConfigKey.RefinementPosition> positions =
                (Collection<FTConfigKey.RefinementPosition>) configValue(FTConfigKey.REFINEMENT_POSITIONS);
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Sample " + key + ": holding out " + heldOut.size() + " genome nodes.");
        }
        // The bits are found by the positions in the store, from a view of it that does not filter.
        return new HoldOutFilter(heldOut, index, index.usesPositions() ? database.convertKMerStore() : null,
                node -> FTConfigKey.RefinementPosition.getMatchingNodeFor(node, positions) != null);
    }

    // The k-mer index ft.kmerIndexBits chooses: the bits or the Bloom filter.
    private ChildIndex kmerIndex() {
        return booleanConfigValue(FTConfigKey.KMER_INDEX_BITS) ? kmerIndexBitsGoal.get()
                : new BloomChildIndex(kmerIndexGoal.get());
    }
}
