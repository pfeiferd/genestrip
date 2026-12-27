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
package org.metagene.genestrip.gdist.fit;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;

import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Fits the lengths of the branches of a given tree to the measured distances between its genomes, by
 * non-negative least squares. The additive model has the distance of two genomes as the sum of the
 * lengths along the path between them, which is linear in the lengths, and a tree of {@code n} genomes
 * gives {@code n (n - 1) / 2} such equations against at most {@code 2n - 3} lengths. So the system is
 * overdetermined, the lengths are fitted to all the distances at once rather than read off any of them,
 * and what the fit cannot account for is left as a residual --- which, read per node, says where the
 * tree and the distances disagree.
 * <p>
 * The topology is not altered: no genome moves and no node is added. What is left out are the nodes with
 * no genome below them, which no distance says anything about. What is tied together are the edges whose
 * lengths no distance can tell apart: a node with a single child lies on every path through it or on
 * none, so its edge and its child's enter every equation together and only their sum is determined. Such
 * a chain of edges is one unknown of the fit, and the length it is given is the length across the chain
 * --- the sum of its edges, which is what the distances determine --- reported once rather than at every
 * edge of it. A root with two children is the same case: no pair separates the two edges below it, so
 * they join into one chain across the root, and the depths of the nodes below such a root are then not
 * determined either.
 */
public class BranchFit {
    private final SmallTaxTree tree;
    private final List<SmallTaxIdNode> genomes;

    // The nodes of the pruned tree, a parent before its children.
    private final List<SmallTaxIdNode> nodes = new ArrayList<>();
    private final Map<SmallTaxIdNode, List<SmallTaxIdNode>> children = new IdentityHashMap<>();
    // The unknown of the fit each node's edge to its parent belongs to, the root excepted.
    private final Map<SmallTaxIdNode, Integer> unknowns = new IdentityHashMap<>();
    // The node each unknown is reported at: the last of its chain in the order of the nodes.
    private int[] reportedAt;
    // The index of each node among them.
    private final Map<SmallTaxIdNode, Integer> at = new IdentityHashMap<>();
    private SmallTaxIdNode root;
    private int unknownCount;

    private double[] lengths;
    private double[] depths;
    private boolean[] depthDetermined;
    private long[] pairsPerNode;
    private double[] squaredResidualPerNode;
    private double residual;
    private long pairs;

    /**
     * Creates the fit over the genomes of a tree.
     *
     * @param tree    the tree whose branches are fitted
     * @param genomes the nodes of the genomes, which are the leaves of the fit, in the order of the
     *                distances
     */
    public BranchFit(SmallTaxTree tree, List<SmallTaxIdNode> genomes) {
        this.tree = tree;
        this.genomes = genomes;
        prune();
        assignUnknowns();
    }

    /**
     * The distances and their weights, as the fit asks for them.
     */
    public interface Distances {
        /**
         * Returns the measured distance of two genomes.
         *
         * @param i the one genome, by its index among them
         * @param j the other genome
         * @return the distance
         */
        double getDistance(int i, int j);

        /**
         * Returns the weight of that distance, the reciprocal of its variance where that is known. One
         * for every pair by default, which weights them alike.
         *
         * @param i the one genome
         * @param j the other genome
         * @return the weight, not negative
         */
        default double getWeight(int i, int j) {
            return 1;
        }
    }

    // The nodes with a genome below them, a parent before its children.
    private void prune() {
        Map<SmallTaxIdNode, Boolean> hasGenome = new IdentityHashMap<>();
        for (SmallTaxIdNode genome : genomes) {
            for (SmallTaxIdNode n = genome; n != null; n = n.getParent()) {
                hasGenome.put(n, Boolean.TRUE);
            }
        }
        root = null;
        for (SmallTaxIdNode genome : genomes) {
            root = root == null ? genome : tree.getLowestCommonAncestor(root, genome);
        }
        if (root == null) {
            return;
        }
        List<SmallTaxIdNode> queue = new ArrayList<>();
        queue.add(root);
        while (!queue.isEmpty()) {
            SmallTaxIdNode node = queue.remove(0);
            at.put(node, nodes.size());
            nodes.add(node);
            List<SmallTaxIdNode> below = new ArrayList<>();
            // A genome is a leaf of the fit whatever the tree has below it.
            if (!isGenome(node) && node.getSubNodes() != null) {
                for (SmallTaxIdNode c : node.getSubNodes()) {
                    if (hasGenome.containsKey(c)) {
                        below.add(c);
                    }
                }
            }
            children.put(node, below);
            queue.addAll(below);
        }
    }

    // Whether a node is one of the genomes, by identity: the tree's nodes are a closed set and do not
    // override equals.
    private boolean isGenome(SmallTaxIdNode node) {
        for (SmallTaxIdNode genome : genomes) {
            if (genome == node) {
                return true;
            }
        }
        return false;
    }

    // One unknown per chain of edges no distance can tell apart.
    private void assignUnknowns() {
        unknownCount = 0;
        for (SmallTaxIdNode node : nodes) {
            List<SmallTaxIdNode> below = children.get(node);
            if (below.size() == 1) {
                // The edge below continues the chain of the edge above, or starts one at the root.
                SmallTaxIdNode child = below.get(0);
                Integer above = unknowns.get(node);
                unknowns.put(child, above == null ? unknownCount++ : above);
            } else if (node == root && below.size() == 2) {
                // No path separates the two edges below a root of degree two: only their sum is known.
                int shared = unknownCount++;
                unknowns.put(below.get(0), shared);
                unknowns.put(below.get(1), shared);
            } else {
                for (SmallTaxIdNode child : below) {
                    unknowns.put(child, unknownCount++);
                }
            }
        }
        reportedAt = new int[unknownCount];
        Arrays.fill(reportedAt, -1);
        for (int i = 0; i < nodes.size(); i++) {
            Integer v = unknowns.get(nodes.get(i));
            if (v != null) {
                reportedAt[v] = i;
            }
        }
    }

    /**
     * Returns the number of unknowns of the fit, the chains of edges whose lengths are determined.
     *
     * @return the number of unknowns
     */
    public int getUnknowns() {
        return unknownCount;
    }

    /**
     * Returns the nodes of the pruned tree, a parent before its children, the root first.
     *
     * @return the nodes
     */
    public List<SmallTaxIdNode> getNodes() {
        return nodes;
    }

    /**
     * Returns the root of the pruned tree, the node at which the genomes meet.
     *
     * @return the root, or {@code null} without genomes
     */
    public SmallTaxIdNode getRoot() {
        return root;
    }

    /**
     * Returns the children of a node in the pruned tree, the genomes counting as leaves.
     *
     * @param node the node
     * @return its children, empty for a leaf
     */
    public List<SmallTaxIdNode> getChildren(SmallTaxIdNode node) {
        return children.getOrDefault(node, new ArrayList<>());
    }

    /**
     * Returns whether the fitted length of a chain is reported at the edge from this node to its parent:
     * the length belongs to the chain as a whole, so one of its edges has to stand for it, and the one
     * chosen is the last of the chain in the order of the nodes, a parent before its children. Reporting
     * it at every edge of the chain would add it up as many times as the chain is long.
     *
     * @param node the node
     * @return whether its edge stands for its chain
     */
    public boolean isChainRepresentative(SmallTaxIdNode node) {
        Integer own = unknowns.get(node);
        Integer index = at.get(node);
        return own != null && index != null && reportedAt[own] == index;
    }

    /**
     * Returns the number of edges the chain of a node's edge spans. A chain of more than one edge means
     * the ranks inside it have no length of their own that the distances determine.
     *
     * @param node the node
     * @return the number of edges, nought for the root
     */
    public int getChainLength(SmallTaxIdNode node) {
        Integer own = unknowns.get(node);
        if (own == null) {
            return 0;
        }
        int res = 0;
        for (SmallTaxIdNode other : nodes) {
            if (own.equals(unknowns.get(other))) {
                res++;
            }
        }
        return res;
    }

    /**
     * Fits the lengths to the given distances.
     *
     * @param distances the measured distances of the pairs of genomes and their weights
     */
    public void fit(Distances distances) {
        int n = genomes.size();
        double[][] g = new double[unknownCount][unknownCount];
        double[] c = new double[unknownCount];
        int[] counts = new int[unknownCount];
        List<Integer> touched = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double weight = distances.getWeight(i, j);
                if (weight <= 0) {
                    continue;
                }
                double d = distances.getDistance(i, j);
                touched.clear();
                path(genomes.get(i), genomes.get(j), counts, touched);
                for (int v : touched) {
                    c[v] += weight * counts[v] * d;
                    for (int w : touched) {
                        g[v][w] += weight * counts[v] * counts[w];
                    }
                }
                for (int v : touched) {
                    counts[v] = 0;
                }
            }
        }
        double[] fitted = new NonNegativeLeastSquares().solve(g, c);
        lengths = new double[unknownCount];
        System.arraycopy(fitted, 0, lengths, 0, unknownCount);
        computeDepths();
        computeResiduals(distances);
    }

    // The unknowns on the path between two genomes. A pair crossing one edge of a chain crosses every
    // edge of it, by what makes it a chain, and what enters the equation is the length across the chain;
    // so an unknown counts once however many of its edges the path traverses.
    private void path(SmallTaxIdNode genome1, SmallTaxIdNode genome2, int[] counts, List<Integer> touched) {
        SmallTaxIdNode meet = tree.getLowestCommonAncestor(genome1, genome2);
        for (int side = 0; side < 2; side++) {
            for (SmallTaxIdNode n = side == 0 ? genome1 : genome2; n != meet && n != null; n = n.getParent()) {
                Integer v = unknowns.get(n);
                if (v != null && counts[v] == 0) {
                    counts[v] = 1;
                    touched.add(v);
                }
            }
        }
    }

    private void computeDepths() {
        depths = new double[nodes.size()];
        depthDetermined = new boolean[nodes.size()];
        // Where the root has two children the two edges below it are one chain, and how its length
        // divides between them is not determined; so no depth below such a root is either.
        boolean rootSplits = children.get(root) != null && children.get(root).size() == 2;
        // Whether the depth a node carries is that of the start of the chain it lies in: a node inside a
        // chain keeps the depth of where the chain began, and the node at the end of it adds the chain's
        // whole length. So the depth below a chain is determined even though the ranks inside it are not.
        boolean[] baseDetermined = new boolean[nodes.size()];
        for (int i = 0; i < nodes.size(); i++) {
            SmallTaxIdNode node = nodes.get(i);
            Integer v = unknowns.get(node);
            if (node == root || v == null) {
                depths[i] = 0;
                depthDetermined[i] = node == root;
                baseDetermined[i] = node == root;
                continue;
            }
            int parent = at.get(node.getParent());
            boolean sameChain = v.equals(unknowns.get(node.getParent()));
            boolean base = sameChain ? baseDetermined[parent] : depthDetermined[parent];
            if (isChainRepresentative(node)) {
                depths[i] = depths[parent] + lengths[v];
                depthDetermined[i] = base && !rootSplits;
            } else {
                // Only the length across the chain is determined, and it is added at the end of it.
                depths[i] = depths[parent];
                depthDetermined[i] = false;
            }
            baseDetermined[i] = base;
        }
    }

    private void computeResiduals(Distances distances) {
        int n = genomes.size();
        pairsPerNode = new long[nodes.size()];
        squaredResidualPerNode = new double[nodes.size()];
        int[] counts = new int[unknownCount];
        List<Integer> touched = new ArrayList<>();
        double sum = 0;
        pairs = 0;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (distances.getWeight(i, j) <= 0) {
                    continue;
                }
                touched.clear();
                path(genomes.get(i), genomes.get(j), counts, touched);
                double fittedDistance = 0;
                for (int v : touched) {
                    fittedDistance += counts[v] * lengths[v];
                    counts[v] = 0;
                }
                double r = fittedDistance - distances.getDistance(i, j);
                sum += r * r;
                pairs++;
                // The pair's residual counts at every node its path crosses.
                SmallTaxIdNode meet = tree.getLowestCommonAncestor(genomes.get(i), genomes.get(j));
                for (int side = 0; side < 2; side++) {
                    for (SmallTaxIdNode node = side == 0 ? genomes.get(i) : genomes.get(j);
                            node != meet && node != null; node = node.getParent()) {
                        Integer index = at.get(node);
                        if (index != null) {
                            pairsPerNode[index]++;
                            squaredResidualPerNode[index] += r * r;
                        }
                    }
                }
            }
        }
        residual = pairs == 0 ? 0 : Math.sqrt(sum / pairs);
    }

    /**
     * Returns the fitted length of the chain a node's edge belongs to.
     *
     * @param node the node
     * @return the length, nought for the root and for a node outside the fit
     */
    public double getLength(SmallTaxIdNode node) {
        Integer v = unknowns.get(node);
        return v == null || lengths == null ? 0 : lengths[v];
    }

    /**
     * Returns the fitted distance between two nodes of the tree, the sum of the fitted lengths along the
     * path between them. A chain of edges counts once, with the length across it, as the fit determines
     * it; so the distance is well defined even where the depths of the nodes inside a chain are not.
     *
     * @param node1 the one node
     * @param node2 the other node
     * @return the distance
     */
    public double getDistance(SmallTaxIdNode node1, SmallTaxIdNode node2) {
        if (lengths == null) {
            return 0;
        }
        SmallTaxIdNode meet = tree.getLowestCommonAncestor(node1, node2);
        double res = 0;
        // An unknown counts once however many of its edges the path traverses, as in path().
        List<Integer> touched = new ArrayList<>();
        for (int side = 0; side < 2; side++) {
            for (SmallTaxIdNode n = side == 0 ? node1 : node2; n != meet && n != null; n = n.getParent()) {
                Integer v = unknowns.get(n);
                if (v != null && !touched.contains(v)) {
                    touched.add(v);
                    res += lengths[v];
                }
            }
        }
        return res;
    }

    /**
     * Returns the distance of a node from the root, the sum of the lengths between them. It is worth
     * anything only where {@link #isDepthDetermined(SmallTaxIdNode)} says so.
     *
     * @param node the node
     * @return the depth
     */
    public double getDepth(SmallTaxIdNode node) {
        Integer index = at.get(node);
        return index == null || depths == null ? 0 : depths[index];
    }

    /**
     * Returns whether the depth of a node is determined by the distances: it is not for a node inside a
     * chain of edges the distances cannot tell apart, nor for any node at all where the root has two
     * children, since how the length below such a root divides between its two sides is not determined.
     * A root of three children or more, which a taxonomy gives far more often than a binary one, fixes
     * its own edges and leaves every depth beneath it determined.
     *
     * @param node the node
     * @return whether its depth is determined
     */
    public boolean isDepthDetermined(SmallTaxIdNode node) {
        Integer index = at.get(node);
        return index != null && depthDetermined != null && depthDetermined[index];
    }

    /**
     * Returns the root-mean-square residual over the pairs whose path crosses the edge from a node to its
     * parent: how much of the distances that edge's part of the tree does not account for.
     *
     * @param node the node
     * @return the residual, nought where no pair crosses it
     */
    public double getResidual(SmallTaxIdNode node) {
        Integer index = at.get(node);
        if (index == null || squaredResidualPerNode == null || pairsPerNode[index] == 0) {
            return 0;
        }
        return Math.sqrt(squaredResidualPerNode[index] / pairsPerNode[index]);
    }

    /**
     * Returns the number of pairs whose path crosses the edge from a node to its parent.
     *
     * @param node the node
     * @return the number of pairs
     */
    public long getPairs(SmallTaxIdNode node) {
        Integer index = at.get(node);
        return index == null || pairsPerNode == null ? 0 : pairsPerNode[index];
    }

    /**
     * Returns the root-mean-square residual over all the pairs fitted: how tree-like the distances are
     * as a whole.
     *
     * @return the residual
     */
    public double getResidual() {
        return residual;
    }

    /**
     * Returns the number of pairs fitted.
     *
     * @return the number of pairs
     */
    public long getPairs() {
        return pairs;
    }

    @Override
    public String toString() {
        return "branch fit of " + genomes.size() + " genomes, " + unknownCount + " lengths over " + pairs
                + " pairs";
    }
}
