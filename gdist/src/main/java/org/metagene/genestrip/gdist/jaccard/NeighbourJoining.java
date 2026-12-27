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

import org.metagene.genestrip.finertree.cluster.DendrogramNode;
import org.metagene.genestrip.finertree.cluster.SimpleAggloClustering;
import org.metagene.genestrip.finertree.cluster.Similarity;

/**
 * Neighbour joining after Saitou and Nei (1987) as a clustering of {@link SimpleAggloClustering} over
 * distances. Of the clusters still apart it merges the pair with the least
 * {@code Q(i, j) = (n - 2) d(i, j) - r_i - r_j}, {@code r_i} being the sum of the distances of {@code i}
 * to all others, and puts the merged cluster at {@code (d(i, l) + d(j, l) - d(i, j)) / 2} from any other
 * {@code l}. So a pair is merged for being close to each other \emph{and} far from the rest, where a
 * linkage merges it for being close alone --- which is what makes neighbour joining assume no clock,
 * while {@code UPGMA} gives an ultrametric tree and thereby does.
 * <p>
 * The values are distances, as {@link #isDistances()} says: the Jaccard index of a pair of genomes does
 * not serve here, only the evolutionary distance derived from it, since both {@code Q} and the formula
 * above are statements about distances and neither survives the transformation.
 * <p>
 * The tree of neighbour joining has no root of its own, which {@link #isRooted()} says: the pairs are not
 * merged in the order of their distances, so the last merge is no more the top of the tree than any other
 * edge is, and the caller roots it by something else. What the merges do yield are the lengths of the two
 * branches below each node, which {@link #merged} records as the node's
 * {@link DendrogramNode#setValue(Object) value}.
 */
public class NeighbourJoining extends SimpleAggloClustering {
    /**
     * Creates the clusterer.
     */
    public NeighbourJoining() {
        super(true);
    }

    /**
     * Returns {@code false}: neighbour joining gives an unrooted tree.
     *
     * @return {@code false}
     */
    @Override
    public boolean isRooted() {
        return false;
    }

    /**
     * Returns {@code false}: {@code Q} is not reducible, depending as it does on the distances of every
     * cluster to every other, so a pair nearest to each other by {@code Q} can cease to be so when some
     * other pair merges. The nearest-neighbour chain would merge pairs this criterion does not choose.
     *
     * @return {@code false}
     */
    @Override
    public boolean isReducible() {
        return false;
    }

    /**
     * Records the lengths of the two branches below a merged cluster as its value, a
     * {@code double[] \{ to child 1, to child 2 \}}. With {@code u} the merged cluster of {@code i} and
     * {@code j}, the additive tree gives {@code d(i, u) = d(i, j) / 2 + (r_i - r_j) / (2 (n - 2))} and
     * {@code d(j, u) = d(i, j) - d(i, u)}: the pair's own distance split between the two, and the half of
     * their difference to all others that each of them accounts for. Where two clusters are left there is
     * no such difference to be had and the distance is halved.
     *
     * @param node     the merged cluster
     * @param sims     the distances as they were before the merge
     * @param bestI    the index of the first merged cluster
     * @param bestJ    the index of the second merged cluster
     * @param clusters the clusters, the two merged ones still apart
     * @param sizes    the number of leaf items contained in each cluster
     */
    @Override
    protected void merged(DendrogramNode node, double[][] sims, int bestI, int bestJ, DendrogramNode[] clusters,
                          int[] sizes) {
        int n = 0;
        for (DendrogramNode c : clusters) {
            if (c != null) {
                n++;
            }
        }
        double d = sims[bestI][bestJ];
        double toI = d / 2;
        if (n > 2) {
            double ri = 0;
            double rj = 0;
            for (int l = 0; l < clusters.length; l++) {
                if (clusters[l] != null) {
                    ri += sims[bestI][l];
                    rj += sims[bestJ][l];
                }
            }
            toI = d / 2 + (ri - rj) / (2.0 * (n - 2));
            // A branch of negative length has no meaning; the additive model can yield one all the same.
            toI = Math.max(0, Math.min(d, toI));
        }
        node.setValue(new double[] { toI, d - toI });
    }

    /**
     * Returns the pair with the least {@code Q}. Where three clusters are left {@code Q} is the same for
     * every pair, and where two are left there is only one.
     *
     * @param sims     the current distances
     * @param clusters the clusters, {@code null} where one has been merged away
     * @param sizes    the number of leaf items contained in each cluster
     * @return the indices of the two clusters to merge
     */
    @Override
    protected int[] selectPair(double[][] sims, DendrogramNode[] clusters, int[] sizes) {
        int n = 0;
        for (DendrogramNode c : clusters) {
            if (c != null) {
                n++;
            }
        }
        if (n <= 3) {
            // Q is then the same for every pair: (n - 2) d(i, j) - r_i - r_j is constant in i and j there.
            return super.selectPair(sims, clusters, sizes);
        }
        // The sum of the distances of each cluster to all others.
        double[] r = new double[clusters.length];
        for (int i = 0; i < clusters.length; i++) {
            if (clusters[i] != null) {
                for (int j = 0; j < clusters.length; j++) {
                    if (clusters[j] != null) {
                        r[i] += sims[i][j];
                    }
                }
            }
        }
        double best = Double.POSITIVE_INFINITY;
        int bestI = 0;
        int bestJ = 0;
        for (int i = 0; i < clusters.length; i++) {
            for (int j = i + 1; j < clusters.length; j++) {
                if (clusters[i] != null && clusters[j] != null) {
                    double q = (n - 2) * sims[i][j] - r[i] - r[j];
                    if (q < best) {
                        best = q;
                        bestI = i;
                        bestJ = j;
                    }
                }
            }
        }
        return new int[] { bestI, bestJ };
    }

    /**
     * Returns the distance of the merged cluster to another, {@code (d(i, l) + d(j, l) - d(i, j)) / 2}:
     * the two merged clusters hang from a node of their own, and the distance of that node to {@code l}
     * is what the additive tree leaves of the two distances once what separates the pair is taken out.
     *
     * @param similarity the original pairwise distances
     * @param sims       the current distances
     * @param bestI      the index of the first merged cluster, which now holds the union
     * @param bestJ      the index of the second merged cluster
     * @param h          the index of the remaining cluster
     * @param sizes      the number of leaf items contained in each cluster
     * @return the distance of the merged cluster to {@code h}
     */
    @Override
    protected double similarity(Similarity similarity, double[][] sims, int bestI, int bestJ, int h, int[] sizes) {
        return (sims[h][bestI] + sims[h][bestJ] - sims[bestI][bestJ]) / 2;
    }
}
