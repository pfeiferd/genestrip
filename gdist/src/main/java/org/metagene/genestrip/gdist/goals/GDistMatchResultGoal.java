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
package org.metagene.genestrip.gdist.goals;

import org.metagene.genestrip.ExecutionContext;
import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.gdist.match.GDistCounter;
import org.metagene.genestrip.gdist.match.GDistCountsPerTaxid;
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
import org.metagene.genestrip.tax.SmallTaxTree;

import java.util.Map;

/**
 * Matches like {@link MatchResultGoal}, with {@link GDistCountsPerTaxid} as the counts of each tax id and
 * a {@link GDistCounter} counting the reads per part of the genome into them.
 *
 * @param <P> the project type
 */
public class GDistMatchResultGoal<P extends GSProject> extends MatchResultGoal<P> {
    private final ObjectGoal<GDistPositions, P> positionsGoal;
    private GDistPositions positions;

    /**
     * Creates the goal; see {@link MatchResultGoal#MatchResultGoal}.
     *
     * @param positionsGoal the goal loading the positions of the database
     */
    @SafeVarargs
    public GDistMatchResultGoal(P project, GoalKey key, ObjectGoal<Map<String, StreamingResourceStream>, P> fastqMapGoal,
                                ObjectGoal<Database, P> storeGoal, ExecutionContext bundle,
                                ObjectGoal<GDistPositions, P> positionsGoal, Goal<P>... deps) {
        super(project, key, fastqMapGoal, storeGoal, bundle, Goal.append(deps, positionsGoal));
        this.positionsGoal = positionsGoal;
    }

    // The positions are needed from the first read on, and by the counts of every tax id.
    @Override
    protected FastqKMerMatcher createMatcher(KMerStore<SmallTaxTree.SmallTaxIdNode> store, SmallTaxTree taxTree,
                                             ExecutionContext bundle, boolean withProbs, String dbMD5) {
        positions = positionsGoal.get();
        if (positions.getEntries() != store.getEntries()) {
            throw new IllegalStateException("The positions are for " + positions.getEntries()
                    + " k-mers, the database has " + store.getEntries() + ".");
        }
        setAfterMatchCallback(new GDistCounter(positions));
        return super.createMatcher(store, taxTree, bundle, withProbs, dbMD5);
    }

    @Override
    protected CountsPerTaxid createCountsPerTaxid(int level, String taxid, int maxReadSizeBytes) {
        return new GDistCountsPerTaxid(level, taxid, maxReadSizeBytes, positions.getBins());
    }
}
