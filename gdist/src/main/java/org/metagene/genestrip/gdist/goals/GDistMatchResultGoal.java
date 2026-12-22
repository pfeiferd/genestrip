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

import java.util.Map;

/**
 * Matches like {@link MatchResultGoal}, with {@link GDistCountsPerTaxid} as the counts of each tax id and
 * a {@link GDistCounter} counting the reads per part of the genome into them.
 *
 * @param <P> the project type
 */
public class GDistMatchResultGoal<P extends GSProject> extends MatchResultGoal<P> {
    private final ObjectGoal<GDistData, P> dataGoal;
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
     * @param deps         further goals this goal depends on
     */
    @SafeVarargs
    public GDistMatchResultGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal,
                                ObjectGoal<Database, P> storeGoal, ExecutionContext bundle,
                                ObjectGoal<GDistData, P> dataGoal, Goal<P>... deps) {
        super(project, key, false, fastqMapGoal, storeGoal, bundle, Goal.append(deps, dataGoal));
        this.dataGoal = dataGoal;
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
        GDistCounter counter = createCounter(positions, taxTree, rank, data.getSources());
        setAfterMatchCallback(counter);
        FastqKMerMatcher matcher = super.createMatcher(store, taxTree, bundle, withProbs, dbMD5);
        // The counter looks at the k-mers of a read for those that have a part, not only at its deepest
        // one.
        matcher.setRecordKMers(true);
        return matcher;
    }

    /**
     * Creates the counter of the reads per part of the genome.
     *
     * @param positions the positions of the database
     * @param taxTree   the tree of the database
     * @param rank      the rank the genome distribution is measured at
     * @param sources   per tax id of a node measured at, the tax id of the node its genome is from, or
     *                  {@code null}
     * @return the counter
     */
    protected GDistCounter createCounter(GDistPositions positions, SmallTaxTree taxTree, Rank rank,
                                         Map<String, String> sources) {
        return new GDistCounter(positions, taxTree, rank, sources);
    }

    /**
     * Returns the k-mers the database stores at or below a node per part of its genome, which its
     * histogram should follow; set as the counts of the node are created.
     *
     * @param taxid the tax id of the node
     * @return the k-mers per part, or {@code null}
     */
    protected long[] expectedFor(String taxid) {
        return kmersPerPart == null ? null : kmersPerPart.get(taxid);
    }

    /**
     * Returns the positions of the database, once the matcher is created.
     *
     * @return the positions
     */
    protected GDistPositions getPositions() {
        return positions;
    }

    /**
     * Returns the rank the genome distribution is measured at.
     *
     * @return the rank
     */
    protected Rank getRank() {
        return rank;
    }

    @Override
    protected CountsPerTaxid createCountsPerTaxid(int level, String taxid, int maxReadSizeBytes) {
        GDistCountsPerTaxid counts = new GDistCountsPerTaxid(level, taxid, maxReadSizeBytes, positions.getBins());
        counts.setExpected(expectedFor(taxid));
        return counts;
    }
}
