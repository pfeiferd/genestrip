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

import java.io.IOException;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.Map;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.match.GDistCountsPerTaxid;
import org.metagene.genestrip.gdist.match.GDistEntropy;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.gdist.topic.ChannelTopicFit;
import org.metagene.genestrip.gdist.topic.ChannelTopicModel;
import org.metagene.genestrip.gdist.topic.BasicTopicFit;
import org.metagene.genestrip.gdist.topic.ContigChannelTopicFit;
import org.metagene.genestrip.gdist.topic.PairChannelTopicFit;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.store.Database;

/**
 * Fits the topic model with binomial channels to the match result of every key the match result goal
 * holds. The model is built from the tree and the k-mers of the database, the rows of the topic model
 * in the database file of gdist and the Jaccard field.
 *
 * @param <P> the project type
 */
public class GDistChannelTopicsGoal<P extends GSProject> extends ObjectGoal<Map<String, ChannelTopicFit.Result>, P> {
    private final ObjectGoal<Map<String, MatchingResult>, P> matchResGoal;
    private final StoreGDistGoal<P> storeGoal;
    private final ObjectGoal<Database, P> dbGoal;
    private final GDistJaccardGoal<P> jaccardGoal;

    /**
     * Creates the goal.
     *
     * @param project      the project
     * @param key          the key of the goal
     * @param matchResGoal the goal of the match results
     * @param storeGoal    the goal of the database file with the rows of the topic model
     * @param dbGoal       the goal loading the database, for its tree and its k-mers per node
     * @param jaccardGoal  the goal of the Jaccard field
     * @param deps         further goals this goal depends on
     */
    @SafeVarargs
    public GDistChannelTopicsGoal(P project, GoalKey key, ObjectGoal<Map<String, MatchingResult>, P> matchResGoal,
                           StoreGDistGoal<P> storeGoal, ObjectGoal<Database, P> dbGoal,
                           GDistJaccardGoal<P> jaccardGoal, Goal<P>... deps) {
        super(project, key, append(deps, matchResGoal, storeGoal, dbGoal, jaccardGoal));
        this.matchResGoal = matchResGoal;
        this.storeGoal = storeGoal;
        this.dbGoal = dbGoal;
        this.jaccardGoal = jaccardGoal;
    }

    @Override
    protected void doMakeThis() {
        Map<String, MatchingResult> results = matchResGoal.get();
        Map<String, ChannelTopicFit.Result> fits = new LinkedHashMap<>();
        if (!results.isEmpty()) {
            ChannelTopicModel model = createModel();
            for (Map.Entry<String, MatchingResult> e : results.entrySet()) {
                ChannelTopicFit.Result fit = createFit(model, e.getValue().getK()).fit(createSample(model, e.getValue()));
                if (fit != null) {
                    fits.put(e.getKey(), fit);
                }
            }
        }
        set(fits);
    }

    /**
     * Builds the topic model of the database.
     *
     * @return the model
     */
    @SuppressWarnings("unchecked")
    protected ChannelTopicModel createModel() {
        Map<String, long[][]> rows;
        GDistJaccard jaccard;
        try {
            rows = (Map<String, long[][]>) GDistDBFile.readEntry(storeGoal.getFile(), GDistDBFile.ROWS_ENTRY);
            jaccard = (GDistJaccard) GDistDBFile.readEntry(jaccardGoal.getFile(), GDistDBFile.JACCARD_ENTRY);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
        if (rows == null) {
            throw new IllegalStateException("No rows of the topic model in " + storeGoal.getFile()
                    + (booleanConfigValue(GDistConfigKey.GD_TOPIC_ROWS) ? "" : ": gd.topicRows is off"));
        }
        if (jaccard == null) {
            throw new IllegalStateException("No Jaccard field in " + jaccardGoal.getFile());
        }
        Database db = dbGoal.get();
        ChannelTopicModel model = new ChannelTopicModel(db.getTaxTree(), db.getStats(), rows, jaccard);
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Topic model of " + model.getGenomeCount() + " genomes and " + model.getInner().length
                    + " inner nodes for unknown members.");
        }
        return model;
    }

    /**
     * Creates the fit for a result.
     *
     * @param model the model
     * @param k     the k-mer size of the result
     * @return the fit
     */
    protected ChannelTopicFit createFit(ChannelTopicModel model, int k) {
        ChannelTopicFit fit = createFitOfModel(model, k);
        fit.setGivenErrorShare(doubleConfigValue(GDistConfigKey.GD_TOPIC_ERROR_SHARE));
        return fit;
    }

    /**
     * Creates the fit of the form of the topic model that is configured.
     *
     * @param model the model
     * @param k     the k-mer size of the result
     * @return the fit
     */
    protected ChannelTopicFit createFitOfModel(ChannelTopicModel model, int k) {
        if (configValue(GDistConfigKey.GD_TOPIC_MODEL) == GDistConfigKey.TopicModel.CONTIG) {
            return new ContigChannelTopicFit(model, doubleConfigValue(GDistConfigKey.GD_TOPIC_TAU),
                    doubleConfigValue(GDistConfigKey.GD_TOPIC_TAU_V), doubleConfigValue(GDistConfigKey.GD_TOPIC_SIGMA),
                    intConfigValue(GDistConfigKey.GD_TOPIC_ITERATIONS), k,
                    doubleConfigValue(GDistConfigKey.GD_TOPIC_CONFIDENCE));
        }
        if (configValue(GDistConfigKey.GD_TOPIC_MODEL) == GDistConfigKey.TopicModel.BASIC) {
            return new BasicTopicFit(model, intConfigValue(GDistConfigKey.GD_TOPIC_ITERATIONS), k,
                    doubleConfigValue(GDistConfigKey.GD_TOPIC_CONFIDENCE));
        }
        if (configValue(GDistConfigKey.GD_TOPIC_MODEL) == GDistConfigKey.TopicModel.PAIR) {
            return new PairChannelTopicFit(model,
                    booleanConfigValue(GDistConfigKey.GD_TOPIC_PAIR_ANCESTORS),
                    booleanConfigValue(GDistConfigKey.GD_TOPIC_PAIR_GENOMES_FIRST),
                    booleanConfigValue(GDistConfigKey.GD_TOPIC_PAIR_OWN_NODE),
                    booleanConfigValue(GDistConfigKey.GD_TOPIC_PAIR_BY_ROW),
                    booleanConfigValue(GDistConfigKey.GD_TOPIC_PAIR_OWN_CLAIM),
                    booleanConfigValue(GDistConfigKey.GD_TOPIC_PAIR_CLAIM_BY_COVER),
                    doubleConfigValue(GDistConfigKey.GD_TOPIC_SIGMA),
                    intConfigValue(GDistConfigKey.GD_TOPIC_ITERATIONS), k,
                    doubleConfigValue(GDistConfigKey.GD_TOPIC_CONFIDENCE));
        }
        return new ChannelTopicFit(model, doubleConfigValue(GDistConfigKey.GD_TOPIC_TAU),
                doubleConfigValue(GDistConfigKey.GD_TOPIC_TAU_V), doubleConfigValue(GDistConfigKey.GD_TOPIC_SIGMA),
                intConfigValue(GDistConfigKey.GD_TOPIC_ITERATIONS), k,
                doubleConfigValue(GDistConfigKey.GD_TOPIC_CONFIDENCE));
    }

    /**
     * Takes the counts of a match result per node of the model: the values {@code gdmatch} writes as
     * {@code kmers}, {@code unique kmers}, {@code kmers hit once}, {@code kmers hit twice},
     * {@code db kmers}, {@code genome distribution rho} and {@code kmers mean error}, and the sum of the
     * {@code reads} classified at the nodes.
     *
     * @param model the model
     * @param res   the result
     * @return the counts
     */
    protected ChannelTopicFit.Sample createSample(ChannelTopicModel model, MatchingResult res) {
        Map<String, Integer> index = new HashMap<>();
        for (int i = 0; i < model.getNodeCount(); i++) {
            index.put(model.getNode(i).getTaxId(), i);
        }
        int rhoParts = intConfigValue(GDistConfigKey.GD_RHO_PARTS);
        ChannelTopicFit.Sample sample = new ChannelTopicFit.Sample(model);
        // The draws of the intervals: the reads with a k-mer counted, which are the classified reads,
        // each classified at one node.
        long reads = 0;
        for (CountsPerTaxid counts : res.getTaxid2Stats().values()) {
            Integer i = counts.getTaxid() == null ? null : index.get(counts.getTaxid());
            if (i == null) {
                continue;
            }
            reads += counts.getReads();
            Long once = counts.getKMersHitOnce();
            Long twice = counts.getKMersHitTwice();
            sample.set(i, counts.getKMers(), counts.getUniqueKMers(), once == null ? 0 : once,
                    twice == null ? 0 : twice, counts.getDbKMers() > 0 ? counts.getDbKMers() : -1,
                    rho(counts, rhoParts), counts.getKMersMeanError());
            sample.setContigs(i, counts.getContigs(), counts.getAverageContigLen(), counts.getContigLenStdDev());
        }
        sample.setReads(reads);
        return sample;
    }

    /**
     * Returns the spread of a node's reads, as {@code genome distribution rho} of {@code gdmatch}.
     *
     * @param counts   the counts of the node
     * @param rhoParts the parts the histogram is coarsened to
     * @return the spread, or {@code NaN} if the node has no histogram
     */
    protected double rho(CountsPerTaxid counts, int rhoParts) {
        long[] histogram = counts instanceof GDistCountsPerTaxid ? ((GDistCountsPerTaxid) counts).getHistogram() : null;
        long[] expected = histogram == null ? null : ((GDistCountsPerTaxid) counts).getExpected();
        return expected == null ? Double.NaN : new GDistEntropy(histogram, expected).getRho(rhoParts);
    }
}
