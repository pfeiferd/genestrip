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
package org.metagene.genestrip.finertree.cluster;

// This follows the simple standard algorithm "HAC" for agglomerative clustering
// as described in Figure 17.2. in Manning's "Introduction to Information Retrieval"
// Too inefficient for larger problems, but sufficient here.
/**
 * Performs hierarchical agglomerative clustering (HAC) over a set of items described by a
 * {@link Similarity} matrix. The implementation follows the simple standard algorithm from
 * Figure 17.2 of Manning's "Introduction to Information Retrieval": it repeatedly merges the two
 * most similar clusters until a single {@link DendrogramNode} tree remains. The way similarities
 * between a newly merged cluster and the remaining clusters are recomputed is controlled by the
 * configured {@link Method linkage method}. The algorithm runs in roughly quadratic time and space
 * and is therefore intended for small problems only.
 * <p>
 * The values may be read as distances instead of as similarities, in which case the pair merged is the
 * nearest rather than the most similar one and the linkages swap their extrema accordingly. Which way
 * round they are read is fixed when the instance is made. A subclass may also decide the pair itself,
 * by {@link #selectPair}, which is what a criterion looking at more than the pair's own value needs.
 */
public class SimpleAggloClustering {
    /**
     * The linkage strategy used to recompute the similarity between a merged cluster and the
     * remaining clusters: nearest-neighbour ({@code SINGLE_LINKAGE}), farthest-neighbour
     * ({@code COMPLETE_LINKAGE}), size-weighted group average ({@code UPGMA}) or simple unweighted
     * group average ({@code WPGMA}).
     */
    public enum Method {
        /** Nearest-neighbour linkage: the similarity of the most similar pair of members. */
        SINGLE_LINKAGE,
        /** Farthest-neighbour linkage: the similarity of the least similar pair of members. */
        COMPLETE_LINKAGE,
        /** Group average weighted by cluster size. */
        UPGMA,
        /** Unweighted group average, i.e. both merged clusters count equally. */
        WPGMA
    };

    private final Method method;
    private final boolean distances;

    /**
     * Creates a clustering instance that merges clusters using the given linkage method, reading the
     * values as similarities.
     *
     * @param method the {@link Method linkage method} used to recompute cluster similarities
     */
    public SimpleAggloClustering(Method method) {
        this(method, false);
    }

    /**
     * Creates a clustering instance that merges clusters using the given linkage method.
     *
     * @param method    the {@link Method linkage method} used to recompute cluster similarities
     * @param distances whether the values are distances, the least being the best, rather than
     *                  similarities, the greatest being the best
     */
    public SimpleAggloClustering(Method method, boolean distances) {
        this.method = method;
        this.distances = distances;
    }

    /**
     * Creates a clustering instance without a linkage method, for a subclass that recomputes the values
     * of a merged cluster itself and therefore overrides {@link #similarity}.
     *
     * @param distances whether the values are distances rather than similarities
     */
    protected SimpleAggloClustering(boolean distances) {
        this.method = null;
        this.distances = distances;
    }

    /**
     * Returns whether the measure is reducible, i.e. whether merging two clusters leaves the merged one
     * no better to any third cluster than the better of the two was: the condition under which the
     * nearest-neighbour chain of {@link #clusterByChain} gives the same hierarchy as searching for the
     * best pair every time, and the faster of the two is used. All four linkages satisfy it. A subclass
     * that decides the pair by a criterion of its own, through {@link #selectPair}, almost certainly does
     * not and says so here, or its criterion is never asked.
     *
     * @return whether the measure is reducible
     */
    public boolean isReducible() {
        return true;
    }

    /**
     * Returns whether the dendrogram is rooted where the clustering leaves it, at the last merge: a
     * linkage merges the clusters in order of their values, so the last merge is the top of the tree.
     * A criterion that does not merge in that order leaves the tree unrooted and says so here, and the
     * caller then roots it by something other than the clustering.
     *
     * @return whether the last merge is the root
     */
    public boolean isRooted() {
        return true;
    }

    /**
     * Returns whether the values are read as distances, the least being the best, rather than as
     * similarities.
     *
     * @return whether they are distances
     */
    public boolean isDistances() {
        return distances;
    }

    /**
     * Returns whether a value is better than another: smaller for distances, greater for similarities.
     *
     * @param value the value
     * @param than  the value to beat
     * @return whether it is better
     */
    protected boolean isBetter(double value, double than) {
        return distances ? value < than : value > than;
    }

    /**
     * Returns the better of two values, that of the nearer or more similar pair.
     *
     * @param value1 the one value
     * @param value2 the other value
     * @return the better of the two
     */
    protected double better(double value1, double value2) {
        return isBetter(value1, value2) ? value1 : value2;
    }

    /**
     * Returns the worse of two values, that of the farther or less similar pair.
     *
     * @param value1 the one value
     * @param value2 the other value
     * @return the worse of the two
     */
    protected double worse(double value1, double value2) {
        return isBetter(value1, value2) ? value2 : value1;
    }

    /**
     * Clusters all items described by the given similarity matrix and returns the root of the
     * resulting dendrogram. Each item initially forms its own leaf cluster; the two most similar
     * clusters are merged repeatedly until a single tree remains, with inter-cluster similarities
     * recomputed after every merge according to the configured {@link Method linkage method}.
     *
     * @param similarity the pairwise {@link Similarity} between the items to cluster
     * @return the root {@link DendrogramNode} of the fully merged dendrogram
     */
    public DendrogramNode cluster(Similarity similarity) {
        return isReducible() ? clusterByChain(similarity) : clusterGreedily(similarity);
    }

    /**
     * Clusters by repeatedly searching the whole of the values for the best pair. Quadratic per merge and
     * so cubic in all, which is what a criterion that is not reducible needs, every merge being able to
     * change which pair is the best.
     *
     * @param similarity the pairwise {@link Similarity} between the items to cluster
     * @return the root {@link DendrogramNode} of the fully merged dendrogram
     */
    protected DendrogramNode clusterGreedily(Similarity similarity) {
        DendrogramNode[] clusters = new DendrogramNode[similarity.values()];
        // Only about half of this array is really needed. (Could optimize, but it's not worth it.)
        double[][] sims = new double[clusters.length][clusters.length];
        int[] sizes = new int[clusters.length];

        for (int i = 0; i < clusters.length; i++) {
            clusters[i] = new DendrogramNode(i, similarity.getSimilarity(i, i));
            sizes[i] = 1;
        }
        for (int i = 0; i < sims.length; i++) {
            for (int j = i + 1; j < sims.length; j++) {
                sims[j][i] = sims[i][j] = similarity.getSimilarity(i, j);
            }
        }

        int bestI = 0;
        for (int k = 0; k < clusters.length - 1; k++) {
            int[] pair = selectPair(sims, clusters, sizes);
            bestI = mergeClusters(similarity, clusters, sims, sizes, pair[0], pair[1]);
        }
        return clusters[bestI];
    }

    /**
     * Clusters by the nearest-neighbour chain of Murtagh: it walks from a cluster to its nearest
     * neighbour, from that one to \emph{its} nearest neighbour and so on, and merges the first pair that
     * is nearest to each other, which the chain reaches after at most as many steps as there are
     * clusters. The chain below the merged pair survives it, which is what makes the whole run quadratic
     * rather than cubic: a merge is found in one walk and the walks together take as many steps as a
     * single search of the whole would.
     * <p>
     * It gives the same hierarchy as searching for the best pair every time, but only for a
     * {@link #isReducible() reducible} measure: merging two clusters must not bring the merged one nearer
     * to a third than both of them were, or a pair nearest to each other could cease to be so and the
     * chain would merge a pair the greedy search would not. The four linkages all satisfy it --- the value
     * of a merged cluster is the better of the two, the worse of the two, or between them --- and the
     * merges may come in another order than the greedy ones where values tie.
     *
     * @param similarity the pairwise {@link Similarity} between the items to cluster
     * @return the root {@link DendrogramNode} of the fully merged dendrogram
     */
    protected DendrogramNode clusterByChain(Similarity similarity) {
        int n = similarity.values();
        DendrogramNode[] clusters = new DendrogramNode[n];
        double[][] sims = new double[n][n];
        int[] sizes = new int[n];
        for (int i = 0; i < n; i++) {
            clusters[i] = new DendrogramNode(i, similarity.getSimilarity(i, i));
            sizes[i] = 1;
        }
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                sims[j][i] = sims[i][j] = similarity.getSimilarity(i, j);
            }
        }
        int[] chain = new int[n + 1];
        int top = -1;
        int last = 0;
        for (int remaining = n; remaining > 1; ) {
            if (top < 0) {
                chain[++top] = firstCluster(clusters);
            }
            int a = chain[top];
            int b = nearestCluster(sims, clusters, a);
            if (top > 0 && chain[top - 1] == b) {
                // The two are nearest to each other, so no other pair is nearer than they are.
                last = mergeClusters(similarity, clusters, sims, sizes, Math.min(a, b), Math.max(a, b));
                top -= 2;
                remaining--;
            } else {
                chain[++top] = b;
            }
        }
        return clusters[last];
    }

    // The first cluster not yet merged away.
    private int firstCluster(DendrogramNode[] clusters) {
        for (int i = 0; i < clusters.length; i++) {
            if (clusters[i] != null) {
                return i;
            }
        }
        return 0;
    }

    // The cluster nearest to, or most similar to, the given one.
    private int nearestCluster(double[][] sims, DendrogramNode[] clusters, int of) {
        double best = distances ? Double.POSITIVE_INFINITY : Double.NEGATIVE_INFINITY;
        int res = of;
        for (int i = 0; i < clusters.length; i++) {
            if (i != of && clusters[i] != null && isBetter(sims[of][i], best)) {
                best = sims[of][i];
                res = i;
            }
        }
        return res;
    }

    /**
     * Merges two clusters: the merged one takes the place of the first, the second is dropped, and the
     * values of the merged one to the clusters still apart are recomputed by the linkage.
     *
     * @param similarity the original pairwise {@link Similarity} of the items being clustered
     * @param clusters   the clusters, {@code null} where one has been merged away
     * @param sims       the current cluster-to-cluster values
     * @param sizes      the number of leaf items contained in each cluster
     * @param bestI      the index of the first cluster, which the merged one takes the place of
     * @param bestJ      the index of the second cluster
     * @return the index of the merged cluster, which is {@code bestI}
     */
    protected int mergeClusters(Similarity similarity, DendrogramNode[] clusters, double[][] sims, int[] sizes,
                                int bestI, int bestJ) {
        DendrogramNode node = new DendrogramNode(clusters[bestI], clusters[bestJ], sims[bestI][bestJ]);
        // Before the update below, which overwrites the values of the merged cluster.
        merged(node, sims, bestI, bestJ, clusters, sizes);
        clusters[bestI] = node;
        clusters[bestJ] = null;
        for (int h = 0; h < clusters.length; h++) {
            if (clusters[h] != null && h != bestI) {
                sims[bestI][h] = sims[h][bestI] = similarity(similarity, sims, bestI, bestJ, h, sizes);
            }
        }
        sizes[bestI] += sizes[bestJ];
        return bestI;
    }

    /**
     * Called for every cluster merged, with the values as they were before the merge, so that a subclass
     * may record what the merge yields beyond the tree --- the lengths of the two branches, for instance,
     * which it can put in the node's {@link DendrogramNode#setValue(Object) value}. Does nothing by
     * default.
     *
     * @param node     the merged cluster
     * @param sims     the values as they were before the merge
     * @param bestI    the index of the first merged cluster
     * @param bestJ    the index of the second merged cluster
     * @param clusters the clusters, {@code null} where one has been merged away, the two merged ones
     *                 still apart
     * @param sizes    the number of leaf items contained in each cluster
     */
    protected void merged(DendrogramNode node, double[][] sims, int bestI, int bestJ, DendrogramNode[] clusters,
                          int[] sizes) {
    }

    /**
     * Returns the two clusters to merge next, as the indices {@code {i, j}} with {@code i < j} of two
     * clusters still apart: the pair whose value is the best, i.e. the nearest or the most similar one.
     * A subclass may decide otherwise, by a criterion of its own.
     *
     * @param sims     the current cluster-to-cluster values
     * @param clusters the clusters, {@code null} where one has been merged away
     * @param sizes    the number of leaf items contained in each cluster
     * @return the indices of the two clusters to merge
     */
    protected int[] selectPair(double[][] sims, DendrogramNode[] clusters, int[] sizes) {
        // No value of a real pair can be worse than this, so the first pair found always wins; a sentinel
        // among the possible values would leave the pair unselected where every pair is worse than it.
        double bestSim = distances ? Double.POSITIVE_INFINITY : Double.NEGATIVE_INFINITY;
        int bestI = 0;
        int bestJ = 0;
        for (int i = 0; i < clusters.length; i++) {
            for (int j = i + 1; j < clusters.length; j++) {
                if (clusters[i] != null && clusters[j] != null) {
                    if (isBetter(sims[i][j], bestSim)) {
                        bestSim = sims[i][j];
                        bestI = i;
                        bestJ = j;
                    }
                }
            }
        }
        return new int[] { bestI, bestJ };
    }

    /**
     * Computes the updated similarity between the freshly merged cluster (the union of clusters
     * {@code bestI} and {@code bestJ}) and the remaining cluster {@code h}, dispatching to the
     * linkage helper that matches the configured {@link Method}.
     *
     * @param similarity the original pairwise {@link Similarity} of the items being clustered
     * @param sims       the current cluster-to-cluster similarity matrix
     * @param bestI      the index of the first cluster that was merged (and now holds the union)
     * @param bestJ      the index of the second cluster that was merged
     * @param h          the index of the remaining cluster whose similarity is being recomputed
     * @param sizes      the number of leaf items contained in each cluster
     * @return the updated similarity between the merged cluster and cluster {@code h}
     */
    protected double similarity(Similarity similarity, double[][] sims, int bestI, int bestJ, int h, int[] sizes) {
        switch (method) {
            case SINGLE_LINKAGE:
                return singleLinkage(sims, bestI, bestJ, h, sizes);
            case COMPLETE_LINKAGE:
                return completeLinkage(sims, bestI, bestJ, h, sizes);
            case UPGMA:
                return upgma(sims, bestI, bestJ, h, sizes);
            default:
                return wpgma(sims, bestI, bestJ, h, sizes);
        }
    }

    /**
     * Computes the single-linkage (nearest-neighbour) similarity between the merged cluster and
     * cluster {@code h} as the better of the two constituent clusters' values to {@code h}: the maximum
     * of their similarities, or the minimum of their distances.
     *
     * @param sims  the current cluster-to-cluster similarity matrix
     * @param bestI the index of the first merged cluster
     * @param bestJ the index of the second merged cluster
     * @param h     the index of the remaining cluster
     * @param sizes the number of leaf items contained in each cluster
     * @return the nearest-neighbour similarity between the merged cluster and cluster {@code h}
     */
    protected double singleLinkage(double[][] sims, int bestI, int bestJ, int h, int[] sizes) {
        return better(sims[h][bestI], sims[h][bestJ]);
    }

    /**
     * Computes the complete-linkage (farthest-neighbour) similarity between the merged cluster and
     * cluster {@code h} as the worse of the two constituent clusters' values to {@code h}: the minimum
     * of their similarities, or the maximum of their distances.
     *
     * @param sims  the current cluster-to-cluster similarity matrix
     * @param bestI the index of the first merged cluster
     * @param bestJ the index of the second merged cluster
     * @param h     the index of the remaining cluster
     * @param sizes the number of leaf items contained in each cluster
     * @return the farthest-neighbour similarity between the merged cluster and cluster {@code h}
     */
    protected double completeLinkage(double[][] sims, int bestI, int bestJ, int h, int[] sizes) {
        return worse(sims[h][bestI], sims[h][bestJ]);
    }

    // According to:
    // https://en.wikipedia.org/wiki/UPGMA
    // Seems to the same as "group average"
    /**
     * Computes the UPGMA (unweighted pair group method with arithmetic mean, i.e. group-average)
     * similarity between the merged cluster and cluster {@code h} as the size-weighted average of
     * the two constituent clusters' similarities to {@code h}.
     *
     * @param sims  the current cluster-to-cluster similarity matrix
     * @param bestI the index of the first merged cluster
     * @param bestJ the index of the second merged cluster
     * @param h     the index of the remaining cluster
     * @param sizes the number of leaf items contained in each cluster, used as averaging weights
     * @return the group-average similarity between the merged cluster and cluster {@code h}
     */
    protected double upgma(double[][] sims, int bestI, int bestJ, int h, int[] sizes) {
        return (sizes[bestI] * sims[h][bestI] + sizes[bestJ] * sims[h][bestJ]) / (sizes[bestI] + sizes[bestJ]);
    }

    /**
     * Computes the WPGMA (weighted pair group method with arithmetic mean) similarity between the
     * merged cluster and cluster {@code h} as the simple, size-independent mean of the two
     * constituent clusters' similarities to {@code h}.
     *
     * @param sims  the current cluster-to-cluster similarity matrix
     * @param bestI the index of the first merged cluster
     * @param bestJ the index of the second merged cluster
     * @param h     the index of the remaining cluster
     * @param sizes the number of leaf items contained in each cluster (unused by this method)
     * @return the unweighted average similarity between the merged cluster and cluster {@code h}
     */
    protected double wpgma(double[][] sims, int bestI, int bestJ, int h, int[] sizes) {
        return (sims[h][bestI] + sims[h][bestJ]) / 2;
    }
}
