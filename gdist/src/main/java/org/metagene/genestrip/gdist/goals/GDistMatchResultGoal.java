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

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.match.GDistCounter;
import org.metagene.genestrip.gdist.match.GDistCountsPerTaxid;
import org.metagene.genestrip.gdist.store.GDistData;
import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.goals.MatchResultGoal;
import org.metagene.genestrip.io.StreamingResourceStream;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.match.CountsPerTaxid;
import org.metagene.genestrip.match.FastqKMerMatcher;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;

import java.util.ArrayList;
import java.util.Collection;
import java.util.List;
import java.util.Map;

import org.metagene.genestrip.finertree.FTConfigKey;
import org.metagene.genestrip.gdist.match.HoldOutFilter;
import org.metagene.genestrip.probfilter.ProbFilter;

/**
 * Matches like {@link MatchResultGoal}, with {@link GDistCountsPerTaxid} as the counts of each tax id and
 * a {@link GDistCounter} counting the reads per part of the genome into them.
 *
 * @param <P> the project type
 */
public class GDistMatchResultGoal<P extends GSProject> extends MatchResultGoal<P> {
    private final ObjectGoal<GDistData, P> dataGoal;
    private final ObjectGoal<ProbFilter, P> kmerIndexGoal;
    // The k-mer index, once loaded.
    private ProbFilter index;
    private final Rank rank;
    private GDistPositions positions;
    // Per tax id of a data or genome node, the k-mers stored at it per part of its genome.
    private Map<String, long[]> kmersPerPart;

    /**
     * Creates the goal; see {@link MatchResultGoal#MatchResultGoal}.
     *
     * @param project      the project
     * @param key          the key of the goal
     * @param fastqMapGoal the goal of the fastq map
     * @param storeGoal    the goal loading the database
     * @param bundle       the execution context for matching
     * @param dataGoal the goal loading the positions and the k-mers per part of the database
     * @param kmerIndexGoal the goal loading the k-mer index of FT on the same database, asked for only
     *                      when genomes are held out ({@link GDistConfigKey#GD_HOLD_OUT}); {@code null}
     *                      where holding out is not supported
     * @param deps         further goals this goal depends on
     */
    @SafeVarargs
    public GDistMatchResultGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal,
                                ObjectGoal<Database, P> storeGoal, ExecutionContext bundle,
                                ObjectGoal<GDistData, P> dataGoal, ObjectGoal<ProbFilter, P> kmerIndexGoal,
                                Goal<P>... deps) {
        super(project, key, false, fastqMapGoal, storeGoal, bundle, Goal.append(deps, dataGoal));
        this.dataGoal = dataGoal;
        this.kmerIndexGoal = kmerIndexGoal;
        rank = (Rank) project.configValue(GDistConfigKey.GD_RANK);
    }

    // The positions are needed from the first read on, and by the counts of every tax id.
    @Override
    protected FastqKMerMatcher createMatcher(KMerStore<SmallTaxTree.SmallTaxIdNode> store, SmallTaxTree taxTree,
                                             ExecutionContext bundle, boolean withProbs, String dbMD5) {
        GDistData data = dataGoal.get();
        positions = data.getPositions();
        if (positions.getEntries() != store.getEntries()) {
            throw new IllegalStateException("The positions are for " + positions.getEntries()
                    + " k-mers, the database has " + store.getEntries() + ".");
        }
        kmersPerPart = data.getKMersPerPart();
        if (kmersPerPart == null) {
            // A database file from before the k-mers per part were stored with the positions.
            long start = System.currentTimeMillis();
            kmersPerPart = positions.countKMersPerPart(store, rank);
            if (getLogger().isInfoEnabled()) {
                getLogger().info("Counted the k-mers per part of the genome for " + kmersPerPart.size()
                        + " nodes in " + (System.currentTimeMillis() - start) / 1000 + " s.");
            }
        }
        GDistCounter counter = new GDistCounter(positions, taxTree, rank, data.getSources());
        setAfterMatchCallback(counter);
        FastqKMerMatcher matcher = super.createMatcher(store, taxTree, bundle, withProbs, dbMD5);
        // The counter looks at the k-mers of a read for those that have a part, not only at its deepest
        // one.
        matcher.setRecordKMers(true);
        return matcher;
    }

    // The genomes of gd.holdOut are matched as if they had not been entered, for every key alike.
    @Override
    protected KMerStore.LookupFilter<SmallTaxTree.SmallTaxIdNode> createLookupFilter(Database database, String key) {
        return createHoldOutFilter(database, stringConfigValue(GDistConfigKey.GD_HOLD_OUT));
    }

    /**
     * Returns the filter that matches the given nodes as if they had not been entered (see
     * {@link HoldOutFilter}). The k-mer index is a lazy dependency: it is loaded, and built if need be,
     * only when nodes are held out.
     *
     * @param database the database matched against
     * @param spec     the tax ids of the nodes to hold out, separated by commas
     * @return the filter, or {@code null} if no node is held out
     */
    protected KMerStore.LookupFilter<SmallTaxTree.SmallTaxIdNode> createHoldOutFilter(Database database, String spec) {
        if (spec == null || spec.trim().isEmpty()) {
            return null;
        }
        if (kmerIndexGoal == null) {
            throw new IllegalStateException("'" + GDistConfigKey.GD_HOLD_OUT.getName() + "' is not supported by '"
                    + getKey().getName() + "'.");
        }
        List<SmallTaxTree.SmallTaxIdNode> heldOut = new ArrayList<>();
        for (String taxId : spec.split(",")) {
            taxId = taxId.trim();
            if (taxId.isEmpty()) {
                continue;
            }
            SmallTaxTree.SmallTaxIdNode node = database.getTaxTree().getNodeByTaxId(taxId);
            if (node == null) {
                throw new IllegalArgumentException("A node to hold out is not in the database: " + taxId);
            }
            heldOut.add(node);
        }
        Collection<FTConfigKey.RefinementPosition> positions =
                (Collection<FTConfigKey.RefinementPosition>) configValue(FTConfigKey.REFINEMENT_POSITIONS);
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Holding out " + heldOut.size() + " nodes: " + spec);
        }
        if (index == null) {
            index = kmerIndexGoal.get();
        }
        return new HoldOutFilter(heldOut, index,
                node -> FTConfigKey.RefinementPosition.getMatchingNodeFor(node, positions) != null)::accept;
    }

    @Override
    protected CountsPerTaxid createCountsPerTaxid(int level, String taxid, int maxReadSizeBytes) {
        GDistCountsPerTaxid counts = new GDistCountsPerTaxid(level, taxid, maxReadSizeBytes, positions.getBins());
        counts.setExpected(kmersPerPart == null ? null : kmersPerPart.get(taxid));
        return counts;
    }
}
