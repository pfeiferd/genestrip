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

import java.util.ArrayList;
import java.util.Arrays;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;

import org.metagene.genestrip.finertree.cluster.DendrogramNode;
import org.metagene.genestrip.finertree.cluster.Similarity;

/**
 * Roots the dendrogram of a clustering that gives an unrooted tree, such as
 * {@link NeighbourJoining}, on the edge that best agrees with a given grouping of the items --- their
 * taxonomic groups, where the clustering is over the genomes of a database. The clustering decides the
 * shape of the tree and the grouping decides only which of its edges the tree hangs from.
 * <p>
 * An edge of the tree splits the items in two. The edge chosen is the one leaving the fewest groups
 * split between the two sides, since a group the reference collection holds together is what a root
 * ought not to cut through; among the edges that leave the same number split, the one whose two sides
 * are farthest apart. The last merge of the clustering, which is where the dendrogram arrives rooted, is
 * not considered specially and is as likely to be chosen as any other edge.
 * <p>
 * The value of each node of the result is the mean over the pairs of items of its two sides, the group
 * average of {@code UPGMA}, since the value a clustering gives a node belongs to the merge that made it
 * and says nothing once the tree hangs elsewhere. The lengths of the branches are carried over, each
 * edge keeping the length it had, except the edge the new root sits on: its length is halved between the
 * two sides, there being nothing in the tree to say where on that edge the root belongs.
 */
public class DendrogramRooting {
    private final Similarity values;
    private final boolean distances;
    // The items below each node, by the identity of the node.
    private final Map<DendrogramNode, int[]> items = new IdentityHashMap<>();
    // The tree without its root: every node by its neighbours.
    private final Map<DendrogramNode, List<DendrogramNode>> neighbours = new IdentityHashMap<>();
    // The length of each edge, by the two nodes it joins.
    private final Map<DendrogramNode, Map<DendrogramNode, Double>> lengths = new IdentityHashMap<>();

    /**
     * Creates the rooting.
     *
     * @param values    the pairwise values of the items, for the value of a node of the result
     * @param distances whether the values are distances rather than similarities
     */
    public DendrogramRooting(Similarity values, boolean distances) {
        this.values = values;
        this.distances = distances;
    }

    /**
     * Returns the dendrogram rooted on the edge that best agrees with the grouping.
     *
     * @param root    the dendrogram as the clustering left it
     * @param groupOf the group of each item, by the item's index; items of the same group belong
     *                together, and a negative group belongs to none
     * @return the rooted dendrogram, or the one given where it has fewer than three items
     */
    public DendrogramNode root(DendrogramNode root, int[] groupOf) {
        items.clear();
        neighbours.clear();
        lengths.clear();
        collect(root);
        if (items.get(root).length < 3) {
            return root;
        }
        // The root of a rooted tree is a node of degree two and no edge of the unrooted tree: its two
        // children are joined to each other instead, by the edge of the two lengths below it.
        DendrogramNode a = root.getChild1();
        DendrogramNode b = root.getChild2();
        neighbours.get(a).remove(root);
        neighbours.get(b).remove(root);
        neighbours.get(a).add(b);
        neighbours.get(b).add(a);
        setLength(a, b, length(root, a) + length(root, b));
        neighbours.remove(root);

        DendrogramNode[] best = null;
        int bestSplit = Integer.MAX_VALUE;
        double bestApart = 0;
        for (Map.Entry<DendrogramNode, List<DendrogramNode>> e : neighbours.entrySet()) {
            for (DendrogramNode other : e.getValue()) {
                // Each edge is seen twice; one orientation is enough.
                if (System.identityHashCode(e.getKey()) > System.identityHashCode(other)) {
                    continue;
                }
                int[] side = itemsTowards(other, e.getKey());
                int split = splitGroups(side, groupOf);
                double apart = mean(side, complement(side, items.get(root)));
                if (split < bestSplit || (split == bestSplit && isFartherApart(apart, bestApart))) {
                    bestSplit = split;
                    bestApart = apart;
                    best = new DendrogramNode[] { e.getKey(), other };
                }
            }
        }
        double half = length(best[0], best[1]) / 2;
        DendrogramNode child1 = build(best[0], best[1], half);
        DendrogramNode child2 = build(best[1], best[0], half);
        DendrogramNode res = new DendrogramNode(child1, child2,
                mean(itemsTowards(best[0], best[1]), itemsTowards(best[1], best[0])));
        res.setValue(new double[] { half, half });
        return res;
    }

    // Whether a value is farther apart than another: greater for distances, smaller for similarities.
    private boolean isFartherApart(double value, double than) {
        return distances ? value > than : value < than;
    }

    // The items below a node and the neighbours of every node, as the dendrogram has them.
    private int[] collect(DendrogramNode node) {
        neighbours.computeIfAbsent(node, n -> new ArrayList<>());
        int[] res;
        if (node.getChild1() == null) {
            res = new int[] { node.getValueIndex() };
        } else {
            double[] below = node.getValue() instanceof double[] ? (double[]) node.getValue() : null;
            int[] left = collect(node.getChild1());
            int[] right = collect(node.getChild2());
            res = new int[left.length + right.length];
            System.arraycopy(left, 0, res, 0, left.length);
            System.arraycopy(right, 0, res, left.length, right.length);
            Arrays.sort(res);
            for (int i = 0; i < 2; i++) {
                DendrogramNode child = i == 0 ? node.getChild1() : node.getChild2();
                neighbours.get(node).add(child);
                neighbours.get(child).add(node);
                setLength(node, child, below == null ? 0 : below[i]);
            }
        }
        items.put(node, res);
        return res;
    }

    private void setLength(DendrogramNode node1, DendrogramNode node2, double length) {
        lengths.computeIfAbsent(node1, n -> new IdentityHashMap<>()).put(node2, length);
        lengths.computeIfAbsent(node2, n -> new IdentityHashMap<>()).put(node1, length);
    }

    private double length(DendrogramNode node1, DendrogramNode node2) {
        Double res = lengths.getOrDefault(node1, new IdentityHashMap<>()).get(node2);
        return res == null ? 0 : res;
    }

    // The items on the side of a node, away from the node it is reached from.
    private int[] itemsTowards(DendrogramNode node, DendrogramNode from) {
        List<Integer> res = new ArrayList<>();
        gather(node, from, res);
        int[] array = new int[res.size()];
        for (int i = 0; i < array.length; i++) {
            array[i] = res.get(i);
        }
        Arrays.sort(array);
        return array;
    }

    private void gather(DendrogramNode node, DendrogramNode from, List<Integer> res) {
        if (node.getChild1() == null) {
            res.add(node.getValueIndex());
        }
        for (DendrogramNode n : neighbours.get(node)) {
            if (n != from) {
                gather(n, node, res);
            }
        }
    }

    private int[] complement(int[] side, int[] all) {
        int[] res = new int[all.length - side.length];
        int at = 0;
        for (int item : all) {
            if (Arrays.binarySearch(side, item) < 0) {
                res[at++] = item;
            }
        }
        return res;
    }

    // The number of groups with items on both sides of a split.
    private int splitGroups(int[] side, int[] groupOf) {
        int res = 0;
        boolean[] counted = new boolean[groupOf.length];
        for (int item : side) {
            int group = groupOf[item];
            if (group >= 0 && !counted[group]) {
                counted[group] = true;
                for (int other = 0; other < groupOf.length; other++) {
                    if (groupOf[other] == group && Arrays.binarySearch(side, other) < 0) {
                        res++;
                        break;
                    }
                }
            }
        }
        return res;
    }

    // The mean value over the pairs of two sets of items.
    private double mean(int[] side1, int[] side2) {
        if (side1.length == 0 || side2.length == 0) {
            return 0;
        }
        double sum = 0;
        for (int i : side1) {
            for (int j : side2) {
                sum += values.getSimilarity(i, j);
            }
        }
        return sum / ((double) side1.length * side2.length);
    }

    // The subtree away from the node it is reached from, with the edge towards that node given a length.
    private DendrogramNode build(DendrogramNode node, DendrogramNode from, double toParent) {
        if (node.getChild1() == null && neighbours.get(node).size() == 1) {
            return new DendrogramNode(node.getValueIndex(), node.getSimilarity());
        }
        List<DendrogramNode> below = new ArrayList<>();
        for (DendrogramNode n : neighbours.get(node)) {
            if (n != from) {
                below.add(n);
            }
        }
        DendrogramNode child1 = build(below.get(0), node, length(node, below.get(0)));
        DendrogramNode child2 = build(below.get(1), node, length(node, below.get(1)));
        DendrogramNode res = new DendrogramNode(child1, child2,
                mean(itemsTowards(below.get(0), node), itemsTowards(below.get(1), node)));
        res.setValue(new double[] { length(node, below.get(0)), length(node, below.get(1)) });
        return res;
    }
}
