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
package org.metagene.genestrip.match;

import it.unimi.dsi.fastutil.objects.Object2LongMap;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.SmallTaxTree;

import java.util.HashMap;
import java.util.Map;

/**
 * Estimates an evolutionary distance for each taxonomy node from the distribution of stored k-mers
 * across the tree. The distance of a node is its height over the leaves, read off the node's own
 * split: the k-mers stored at a node are the ones its two strongest branches share, those along
 * each of the two branches are private to it, and the Jaccard distance that follows from the three
 * counts is the distance between the branches, half of which is the height. The per-node portion is
 * the drop from the node to its strongest child branch, which is the length of that edge.
 * <p>
 * A node whose split says nothing --- no stored k-mers of its own, or fewer than two branches that
 * carry any --- takes the height of its children, and no node is lower than a child of it, so that
 * no edge comes out with a negative length. Equal heights along a chain of nodes mean that the
 * k-mers do not tell those nodes apart, and the edges between them come out with length zero.
 * <p>
 * The estimate reads one database and knows nothing of the pairwise distances between its genomes.
 * It therefore needs a tree whose nodes branch where the genomes differ: on a tree whose genomes
 * mostly sit alone under their species, the splits are far above the genomes and say little.
 */
public class EvoDistanceEstimator {
    /**
     * Creates an evolutionary-distance estimator.
     */
    public EvoDistanceEstimator() {
    }

    /**
     * Computes {@link DistanceInfo} for every node of the database's taxonomy tree.
     *
     * @param database the database whose taxonomy tree and k-mer stats are analyzed
     * @return a map from each taxonomy node to its distance information
     */
    public Map<SmallTaxTree.SmallTaxIdNode, DistanceInfo> computeDistances(Database database) {
        return computeDistances(database.getTaxTree(), database.getStats(), database.getKmerStore().getK());
    }

    /**
     * Computes {@link DistanceInfo} for every node of a taxonomy tree from k-mer counts per tax id.
     *
     * @param tree  the taxonomy tree
     * @param stats the number of k-mers per tax id
     * @param k     the k-mer size
     * @return a map from each taxonomy node to its distance information
     */
    public Map<SmallTaxTree.SmallTaxIdNode, DistanceInfo> computeDistances(SmallTaxTree tree,
                                                                          Object2LongMap<String> stats, int k) {
        Map<SmallTaxTree.SmallTaxIdNode, Double> heights = new HashMap<>();
        height(tree.getRoot(), stats, k, heights);
        Map<SmallTaxTree.SmallTaxIdNode, DistanceInfo> distances = new HashMap<>();
        for (SmallTaxTree.SmallTaxIdNode node : tree) {
            distances.put(node, new DistanceInfo(node, heights.getOrDefault(node, 0d), 0,
                    strongestChild(node, stats)));
        }
        for (DistanceInfo distanceInfo : distances.values()) {
            distanceInfo.updateDistancePortion(distances.get(distanceInfo.getBranch()));
        }
        return distances;
    }

    /**
     * Computes the height of a node and of every node below it, bottom up, and puts them into the
     * given map.
     *
     * @param node    the node
     * @param stats   the number of k-mers per tax id
     * @param k       the k-mer size
     * @param heights the heights so far, added to
     * @return the height of the node
     */
    protected double height(SmallTaxTree.SmallTaxIdNode node, Object2LongMap<String> stats, int k,
                            Map<SmallTaxTree.SmallTaxIdNode, Double> heights) {
        double res = splitHeight(node, stats, k);
        SmallTaxTree.SmallTaxIdNode[] children = node.getSubNodes();
        if (children != null) {
            for (SmallTaxTree.SmallTaxIdNode child : children) {
                res = Math.max(res, height(child, stats, k, heights));
            }
        }
        heights.put(node, res);
        return res;
    }

    /**
     * Returns the height a node's own split gives it: half of {@code 1 - j^(1/k)} over the k-mers
     * stored at the node against those private to its two strongest branches. A node with fewer
     * than two branches carrying k-mers, or with none of its own, gets {@code 0}: its split says
     * nothing, and the height of its children stands.
     *
     * @param node  the node
     * @param stats the number of k-mers per tax id
     * @param k     the k-mer size
     * @return the height from the split
     */
    protected double splitHeight(SmallTaxTree.SmallTaxIdNode node, Object2LongMap<String> stats, int k) {
        long shared = stats.getOrDefault(node.getTaxId(), 0L);
        if (shared == 0) {
            return 0;
        }
        long first = 0;
        long second = 0;
        SmallTaxTree.SmallTaxIdNode[] children = node.getSubNodes();
        if (children != null) {
            for (SmallTaxTree.SmallTaxIdNode child : children) {
                long own = below(child, stats);
                if (own > first) {
                    second = first;
                    first = own;
                } else if (own > second) {
                    second = own;
                }
            }
        }
        if (second == 0) {
            return 0;
        }
        double jaccard = (double) shared / (shared + first + second);
        return (1 - Math.pow(jaccard, 1d / k)) / 2;
    }

    /**
     * Returns the child of a node carrying the most k-mers below it, the branch its distance
     * portion is measured along, or {@code null} for a leaf.
     *
     * @param node  the node
     * @param stats the number of k-mers per tax id
     * @return the strongest child, or {@code null}
     */
    protected SmallTaxTree.SmallTaxIdNode strongestChild(SmallTaxTree.SmallTaxIdNode node,
                                                         Object2LongMap<String> stats) {
        SmallTaxTree.SmallTaxIdNode res = null;
        long max = 0;
        SmallTaxTree.SmallTaxIdNode[] children = node.getSubNodes();
        if (children != null) {
            for (SmallTaxTree.SmallTaxIdNode child : children) {
                long own = below(child, stats);
                if (own > max) {
                    max = own;
                    res = child;
                }
            }
        }
        return res;
    }

    /**
     * Returns the k-mers along the strongest path from a node downwards: its own plus the most any
     * of its children carries below it --- what a branch of a split holds privately, in the terms
     * of {@link #splitHeight}.
     *
     * @param node  the node
     * @param stats the number of k-mers per tax id
     * @return the k-mers along the strongest path below the node, the node's own included
     */
    protected long below(SmallTaxTree.SmallTaxIdNode node, Object2LongMap<String> stats) {
        long childMax = 0;
        SmallTaxTree.SmallTaxIdNode[] children = node.getSubNodes();
        if (children != null) {
            for (SmallTaxTree.SmallTaxIdNode child : children) {
                childMax = Math.max(childMax, below(child, stats));
            }
        }
        return childMax + stats.getOrDefault(node.getTaxId(), 0L);
    }

    /**
     * The distance of a single taxonomy node --- its height over the leaves --- together with the
     * portion of it belonging to the edge down to its strongest child branch, and that branch.
     */
    public static class DistanceInfo {
        private final SmallTaxTree.SmallTaxIdNode node;
        private final double distance;
        private final SmallTaxTree.SmallTaxIdNode branch;
        private double distancePortion;

        /**
         * Returns the taxonomy node this distance information describes.
         *
         * @return the taxonomy node this distance information describes
         */
        /**
         * Creates a distance for a node from values arrived at otherwise --- by fitting the branch
         * lengths of the tree to the measured distances of its genomes, for instance, which gives a
         * length per branch without reading the k-mers of a single database.
         *
         * @param node            the node
         * @param distance        the distance of the node from the root of the tree
         * @param distancePortion the part of it belonging to the branch from its parent to itself
         * @param branch          the child of the node the distance is measured along, or {@code null}
         */
        public DistanceInfo(SmallTaxTree.SmallTaxIdNode node, double distance, double distancePortion,
                            SmallTaxTree.SmallTaxIdNode branch) {
            this.node = node;
            this.distance = distance;
            this.distancePortion = distancePortion;
            this.branch = branch;
        }

        public SmallTaxTree.SmallTaxIdNode getNode() {
            return node;
        }

        private void updateDistancePortion(DistanceInfo childInfo) {
            distancePortion = distance - (childInfo == null ? 0 : childInfo.distance);
        }

        /**
         * Returns the evolutionary distance estimate for this node, its height over the leaves.
         *
         * @return the evolutionary distance estimate for this node
         */
        public double getDistance() {
            return distance;
        }

        /**
         * Returns the portion of the distance belonging to the edge from this node down to its
         * strongest child branch, that edge's length.
         *
         * @return the portion of the distance belonging to the edge below this node
         */
        public double getDistancePortion() {
            return distancePortion;
        }

        /**
         * Returns the child branch that carries the most k-mers below it, or {@code null}
         * for a leaf.
         *
         * @return the strongest child branch, or {@code null} for a leaf
         */
        public SmallTaxTree.SmallTaxIdNode getBranch() {
            return branch;
        }
    }
}
