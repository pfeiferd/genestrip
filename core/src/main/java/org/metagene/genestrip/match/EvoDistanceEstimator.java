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
 * the drop from the node's parent to the node, which is the length of the edge above it: summed
 * along the path to the root it gives the node's distance from the root exactly, and every edge of
 * the tree carries one, leaves included.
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
        Map<SmallTaxTree.SmallTaxIdNode, Long> belows = new HashMap<>();
        below(tree.getRoot(), stats, belows);
        Map<SmallTaxTree.SmallTaxIdNode, Double> heights = new HashMap<>();
        height(tree.getRoot(), stats, k, belows, maxSplitHeight(tree.getRoot(), stats, k, belows), heights);
        Map<SmallTaxTree.SmallTaxIdNode, DistanceInfo> distances = new HashMap<>();
        for (SmallTaxTree.SmallTaxIdNode node : tree) {
            distances.put(node, new DistanceInfo(node, heights.getOrDefault(node, 0d), 0,
                    strongestChild(node, belows)));
        }
        for (DistanceInfo distanceInfo : distances.values()) {
            distanceInfo.updateDistancePortion(distances.get(distanceInfo.getNode().getParent()));
        }
        return distances;
    }

    /**
     * Returns the largest height any split at or below a node gives, which is the height the nodes
     * above the topmost split take: they have no split of their own to be read from, and the tree
     * can be no lower than its deepest split.
     *
     * @param node   the node
     * @param stats  the number of k-mers per tax id
     * @param k      the k-mer size
     * @param belows the k-mers along the strongest path below each node
     * @return the largest split height at or below the node
     */
    protected double maxSplitHeight(SmallTaxTree.SmallTaxIdNode node, Object2LongMap<String> stats, int k,
                                    Map<SmallTaxTree.SmallTaxIdNode, Long> belows) {
        double res = splitHeight(node, stats, k, belows);
        SmallTaxTree.SmallTaxIdNode[] children = node.getSubNodes();
        if (children != null) {
            for (SmallTaxTree.SmallTaxIdNode child : children) {
                res = Math.max(res, maxSplitHeight(child, stats, k, belows));
            }
        }
        return res;
    }

    /**
     * Computes the height of a node and of every node below it, top down, and puts them into the
     * given map: a node takes the height its own split gives it, but no more than its parent's, and
     * a node whose split says nothing takes its parent's. A leaf is at {@code 0}.
     * <p>
     * Capping downwards rather than lifting upwards is what the measurements favour. A split read
     * off few k-mers of its own against large branches comes out close to the maximum whether the
     * branches are far apart or not, and lifting would let one such node set the height of every
     * node above it; capping holds it to what its ancestors measured from more k-mers. The price is
     * the mirror image: a narrow split high up flattens the finer splits below it.
     *
     * @param node    the node
     * @param stats   the number of k-mers per tax id
     * @param k       the k-mer size
     * @param belows  the k-mers along the strongest path below each node
     * @param cap     the height of the node's parent, or that of the deepest split for the root
     * @param heights the heights so far, added to
     */
    protected void height(SmallTaxTree.SmallTaxIdNode node, Object2LongMap<String> stats, int k,
                          Map<SmallTaxTree.SmallTaxIdNode, Long> belows, double cap,
                          Map<SmallTaxTree.SmallTaxIdNode, Double> heights) {
        SmallTaxTree.SmallTaxIdNode[] children = node.getSubNodes();
        double res;
        if (children == null || children.length == 0) {
            res = 0;
        } else {
            double own = splitHeight(node, stats, k, belows);
            res = own == 0 ? cap : Math.min(own, cap);
        }
        heights.put(node, res);
        if (children != null) {
            for (SmallTaxTree.SmallTaxIdNode child : children) {
                height(child, stats, k, belows, res, heights);
            }
        }
    }

    /**
     * Returns the height a node's own split gives it: half of {@code 1 - j^(1/k)} over the k-mers
     * stored at the node against those private to its two strongest branches. A node with fewer
     * than two branches carrying k-mers, or with none of its own, gets {@code 0}: its split says
     * nothing, and the height of its children stands.
     *
     * @param node   the node
     * @param stats  the number of k-mers per tax id
     * @param k      the k-mer size
     * @param belows the k-mers along the strongest path below each node
     * @return the height from the split
     */
    protected double splitHeight(SmallTaxTree.SmallTaxIdNode node, Object2LongMap<String> stats, int k,
                                 Map<SmallTaxTree.SmallTaxIdNode, Long> belows) {
        long shared = stats.getOrDefault(node.getTaxId(), 0L);
        if (shared == 0) {
            return 0;
        }
        long first = 0;
        long second = 0;
        SmallTaxTree.SmallTaxIdNode[] children = node.getSubNodes();
        if (children != null) {
            for (SmallTaxTree.SmallTaxIdNode child : children) {
                long own = belows.getOrDefault(child, 0L);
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
     * @param node   the node
     * @param belows the k-mers along the strongest path below each node
     * @return the strongest child, or {@code null}
     */
    protected SmallTaxTree.SmallTaxIdNode strongestChild(SmallTaxTree.SmallTaxIdNode node,
                                                         Map<SmallTaxTree.SmallTaxIdNode, Long> belows) {
        SmallTaxTree.SmallTaxIdNode res = null;
        long max = 0;
        SmallTaxTree.SmallTaxIdNode[] children = node.getSubNodes();
        if (children != null) {
            for (SmallTaxTree.SmallTaxIdNode child : children) {
                long own = belows.getOrDefault(child, 0L);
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
     * @param node   the node
     * @param stats  the number of k-mers per tax id
     * @param belows the counts so far, added to for the node and every node below it
     * @return the k-mers along the strongest path below the node, the node's own included
     */
    protected long below(SmallTaxTree.SmallTaxIdNode node, Object2LongMap<String> stats,
                         Map<SmallTaxTree.SmallTaxIdNode, Long> belows) {
        long childMax = 0;
        SmallTaxTree.SmallTaxIdNode[] children = node.getSubNodes();
        if (children != null) {
            for (SmallTaxTree.SmallTaxIdNode child : children) {
                childMax = Math.max(childMax, below(child, stats, belows));
            }
        }
        long res = childMax + stats.getOrDefault(node.getTaxId(), 0L);
        belows.put(node, res);
        return res;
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
         * @param distancePortion the part of it belonging to the edge from its parent to itself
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

        private void updateDistancePortion(DistanceInfo parentInfo) {
            distancePortion = parentInfo == null ? 0 : parentInfo.distance - distance;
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
         * Returns the portion of the distance belonging to the edge from this node's parent down to
         * it, that edge's length, and {@code 0} at the root.
         *
         * @return the portion of the distance belonging to the edge above this node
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
