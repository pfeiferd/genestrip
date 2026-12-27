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
package org.metagene.genestrip.gdist.jaccard;

import org.metagene.genestrip.finertree.cluster.SimpleAggloClustering;

/**
 * How {@code gdjaccardtree} turns the Jaccard field into a tree: by one of the linkages of
 * {@link SimpleAggloClustering}, or by {@link NeighbourJoining}.
 */
public enum TreeMethod {
    /** Nearest-neighbour linkage. */
    SINGLE_LINKAGE(SimpleAggloClustering.Method.SINGLE_LINKAGE),
    /** Farthest-neighbour linkage. */
    COMPLETE_LINKAGE(SimpleAggloClustering.Method.COMPLETE_LINKAGE),
    /** Group average weighted by cluster size. */
    UPGMA(SimpleAggloClustering.Method.UPGMA),
    /** Unweighted group average. */
    WPGMA(SimpleAggloClustering.Method.WPGMA),
    /** Neighbour joining on the evolutionary distances of the pairs. */
    NJ(null);

    private final SimpleAggloClustering.Method linkage;

    TreeMethod(SimpleAggloClustering.Method linkage) {
        this.linkage = linkage;
    }

    /**
     * Returns the linkage of {@link SimpleAggloClustering} this method stands for.
     *
     * @return the linkage, or {@code null} for {@link #NJ}
     */
    public SimpleAggloClustering.Method getLinkage() {
        return linkage;
    }
}
