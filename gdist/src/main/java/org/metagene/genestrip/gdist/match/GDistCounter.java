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
package org.metagene.genestrip.gdist.match;

import org.metagene.genestrip.gdist.store.GDistPositions;
import org.metagene.genestrip.goals.MatchResultGoal;
import org.metagene.genestrip.match.FastqKMerMatcher;
import org.metagene.genestrip.match.MatchingResult;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;

/**
 * Counts, while reads are matched, each read in the part of the genome of its deepest k-mer.
 * <p>
 * A read counts if its deepest k-mer (see {@link FastqKMerMatcher.MatcherReadEntry#deepestNode}) is
 * stored at a data or genome node, and that node is the read's class or lies below it. It is then
 * counted in the {@link GDistCountsPerTaxid} of that node. Called by the matcher from several threads
 * at once.
 */
public class GDistCounter implements MatchResultGoal.AfterMatchCallback {
    private final GDistPositions positions;

    /**
     * Creates the counter.
     *
     * @param positions the positions of the database matched against
     */
    public GDistCounter(GDistPositions positions) {
        this.positions = positions;
    }

    @Override
    public void afterMatch(FastqKMerMatcher.MatcherReadEntry entry, boolean found) {
        SmallTaxTree.SmallTaxIdNode deepest = entry.deepestNode;
        SmallTaxTree.SmallTaxIdNode classNode = entry.classNode;
        if (!found || deepest == null || classNode == null || !(entry.deepestCounts instanceof GDistCountsPerTaxid)) {
            return;
        }
        int rank = deepest.getRankOrdinal();
        if ((rank == Rank.DATA.ordinal() || rank == Rank.GENOME.ordinal()) && isAtOrBelow(deepest, classNode)) {
            ((GDistCountsPerTaxid) entry.deepestCounts).countRead(positions.get(entry.deepestPos));
        }
    }

    private static boolean isAtOrBelow(SmallTaxTree.SmallTaxIdNode node, SmallTaxTree.SmallTaxIdNode ancestor) {
        int depth = ancestor.getDepth();
        for (SmallTaxTree.SmallTaxIdNode n = node; n != null && n.getDepth() >= depth; n = n.getParent()) {
            if (n == ancestor) {
                return true;
            }
        }
        return false;
    }

    // The counts are in the result already.
    @Override
    public void afterKey(String key, MatchingResult res) {
    }
}
