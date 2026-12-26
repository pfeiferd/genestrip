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
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import org.metagene.genestrip.finertree.goals.KMerIntersectCountGoal.IntersectionsPerNode;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

import it.unimi.dsi.fastutil.objects.Object2LongMap;

/**
 * Computes the Jaccard field of a database from what the database already knows, without reading a
 * genome.
 * <p>
 * Two genomes can share a k-mer only on the path from the node where they meet to the root, since the
 * update leaves a k-mer of both at or above that node. At the meeting node the two lie in different
 * child subtrees, and the k-mer index of Genestrip-FT has counted what every pair of child subtrees of
 * a node shares at it. At the nodes above, the shared k-mers are estimated from the rows of the topic
 * model, taking the two genomes as independent there: the k-mers of the one at the node times those of
 * the other, by the k-mers the database holds at the node.
 * <p>
 * The counts of the index are too high by its false positives. They are corrected with the index's
 * false positive probability, see {@link #carried(SmallTaxIdNode, int)} and
 * {@link #shared(SmallTaxIdNode, int, int)}.
 */
public class JaccardComputer {
    private final SmallTaxTree tree;
    private final Object2LongMap<String> kmersPerNode;
    private final IntersectionsPerNode intersections;
    private final double indexFpp;
    // The nodes the index has counts for, by tax id: they may be nodes of another tree than this one.
    private final Map<String, SmallTaxIdNode> countNodes;

    /**
     * Creates the computer.
     *
     * @param tree          the tree of the database
     * @param kmersPerNode  the k-mers the database holds per tax id
     * @param intersections the counts of the k-mer index per node and pair of child subtrees, or
     *                      {@code null} to estimate everything
     * @param indexFpp      the false positive probability of the k-mer index
     */
    public JaccardComputer(SmallTaxTree tree, Object2LongMap<String> kmersPerNode,
                           IntersectionsPerNode intersections, double indexFpp) {
        this.tree = tree;
        this.kmersPerNode = kmersPerNode;
        this.intersections = intersections;
        this.indexFpp = indexFpp;
        countNodes = new HashMap<>();
        if (intersections != null) {
            for (SmallTaxIdNode n : intersections.getParentNodes()) {
                countNodes.put(n.getTaxId(), n);
            }
        }
    }

    // A genome: its path from its node to the root and its k-mers at the nodes of the path.
    private static class Genome {
        SmallTaxIdNode[] path;
        long[] kmers;
        long total;
    }

    /**
     * Computes the field.
     *
     * @param rows the rows of the topic model: per tax id of a node, one row per genome sitting there,
     *             each the k-mers held at the nodes of the path from that node to the root
     * @return the field, the genomes in the order of their nodes' tax ids and of their rows
     */
    public GDistJaccard compute(Map<String, long[][]> rows) {
        return compute(rows, null);
    }

    /**
     * Computes the field, with the distinct k-mers of the rows read from FASTQ files. A row counts every
     * occurrence of a k-mer, and reads count it about as often as they cover it; such a row is scaled so
     * that it sums to its distinct k-mers, the coverage taken as even along the path. A row of a FASTA
     * genome is taken as it is.
     *
     * @param rows     the rows, as for {@link #compute(Map)}
     * @param distinct per tax id of a node, the distinct k-mers of each of its rows, nought for one to take
     *                 as it is; or {@code null}
     * @return the field
     */
    public GDistJaccard compute(Map<String, long[][]> rows, Map<String, long[]> distinct) {
        List<Genome> genomes = new ArrayList<>();
        List<String> taxIds = new ArrayList<>();
        List<Integer> indices = new ArrayList<>();
        // The genomes below each node and directly at it, to tell a subtree with one genome.
        Map<SmallTaxIdNode, int[]> below = new IdentityHashMap<>();
        Map<SmallTaxIdNode, int[]> at = new IdentityHashMap<>();
        for (Map.Entry<String, long[][]> e : new TreeMap<>(rows).entrySet()) {
            SmallTaxIdNode node = tree.getNodeByTaxId(e.getKey());
            if (node == null) {
                continue;
            }
            List<SmallTaxIdNode> path = new ArrayList<>();
            for (SmallTaxIdNode n = node; n != null; n = n.getParent()) {
                path.add(n);
            }
            long[][] nodeRows = e.getValue();
            long[] nodeDistinct = distinct == null ? null : distinct.get(e.getKey());
            for (int i = 0; i < nodeRows.length; i++) {
                Genome genome = new Genome();
                genome.path = path.toArray(new SmallTaxIdNode[0]);
                genome.kmers = new long[genome.path.length];
                long sum = 0;
                for (int d = 0; d < genome.kmers.length && d < nodeRows[i].length; d++) {
                    sum += nodeRows[i][d];
                }
                long target = nodeDistinct != null && i < nodeDistinct.length && nodeDistinct[i] > 0
                        ? nodeDistinct[i] : sum;
                double scale = sum > 0 ? (double) target / sum : 1;
                for (int d = 0; d < genome.kmers.length && d < nodeRows[i].length; d++) {
                    genome.kmers[d] = Math.round(nodeRows[i][d] * scale);
                    genome.total += genome.kmers[d];
                }
                genomes.add(genome);
                taxIds.add(e.getKey());
                indices.add(i);
                at.computeIfAbsent(node, n -> new int[1])[0]++;
                for (SmallTaxIdNode n : path) {
                    below.computeIfAbsent(n, x -> new int[1])[0]++;
                }
            }
        }
        int count = genomes.size();
        int[] indexAtNode = new int[count];
        for (int i = 0; i < count; i++) {
            indexAtNode[i] = indices.get(i);
        }
        GDistJaccard res = new GDistJaccard(taxIds.toArray(new String[0]), indexAtNode);
        byte[] kind = new byte[1];
        for (int j = 1; j < count; j++) {
            Genome h = genomes.get(j);
            for (int i = 0; i < j; i++) {
                Genome g = genomes.get(i);
                double shared = sharedKMers(g, h, below, at, kind);
                double union = g.total + h.total - shared;
                res.set(i, j, union > 0 ? Math.max(0, Math.min(1, shared / union)) : 0, kind[0]);
            }
        }
        return res;
    }

    // The k-mers two genomes share: at their meeting node from the index where it has counts, at the
    // nodes above it estimated, among the k-mers the child subtree holding both carries there.
    /**
     * Returns the node the index has the counts of a node under: the one of the same tax id, as the counts
     * may have been made on another copy of the tree.
     *
     * @param node the node of this tree
     * @return the node of the counts, or {@code null} if there are none
     */
    protected SmallTaxIdNode countNode(SmallTaxIdNode node) {
        return countNodes.get(node.getTaxId());
    }

    /**
     * Returns the slot of the counts of the index for a child of a meeting node: the index of the child's
     * tax id among the children of the node of the counts.
     *
     * @param meet  the meeting node
     * @param child the child
     * @return the slot, or -1 if the node of the counts has no such child
     */
    protected int slotOf(SmallTaxIdNode meet, SmallTaxIdNode child) {
        SmallTaxIdNode[] children = countNode(meet).getSubNodes();
        for (int i = 0; i < children.length; i++) {
            if (children[i].getTaxId().equals(child.getTaxId())) {
                return i;
            }
        }
        return -1;
    }

    /**
     * Returns the slot of the counts of the index for the genomes sitting at a meeting node itself: the one
     * after the children of the node of the counts.
     *
     * @param meet the meeting node
     * @return the slot
     */
    protected int otherSlot(SmallTaxIdNode meet) {
        return countNode(meet).getSubNodes().length;
    }

    private double sharedKMers(Genome g, Genome h, Map<SmallTaxIdNode, int[]> below, Map<SmallTaxIdNode, int[]> at,
                               byte[] kind) {
        // The paths end at the root: aligned from their ends, they agree up to the meeting node.
        int dg = g.path.length - 1;
        int dh = h.path.length - 1;
        if (g.path[dg] != h.path[dh]) {
            kind[0] = GDistJaccard.ESTIMATED;
            return 0;
        }
        while (dg > 0 && dh > 0 && g.path[dg - 1] == h.path[dh - 1]) {
            dg--;
            dh--;
        }
        SmallTaxIdNode meet = g.path[dg];
        double shared = 0;
        if (hasCounts(meet)) {
            // A genome sitting at the meeting node itself is in the slot after the children.
            int other = otherSlot(meet);
            int slotG = dg == 0 ? other : slotOf(meet, g.path[dg - 1]);
            int slotH = dh == 0 ? other : slotOf(meet, h.path[dh - 1]);
            boolean oneG = (dg == 0 ? at.get(meet)[0] : below.get(g.path[dg - 1])[0]) == 1;
            boolean oneH = (dh == 0 ? at.get(meet)[0] : below.get(h.path[dh - 1])[0]) == 1;
            if (slotG < 0 || slotH < 0) {
                kind[0] = GDistJaccard.ESTIMATED;
                shared = estimated(meet, g.kmers[dg], h.kmers[dh]);
                for (dg++, dh++; dg < g.path.length; dg++, dh++) {
                    shared += estimatedIn(g.path[dg], g.path[dg - 1], g.kmers[dg], h.kmers[dh]);
                }
                return shared;
            }
            double carriedG = carried(meet, slotG);
            double carriedH = carried(meet, slotH);
            double both = slotG == slotH ? carriedG : shared(meet, slotG, slotH);
            // A subtree with one genome carries what that genome carries. Of a subtree with more, the
            // genome has its share of the k-mers the subtree carries at the node.
            double shareG = oneG ? 1 : share(g.kmers[dg], carriedG);
            double shareH = oneH ? 1 : share(h.kmers[dh], carriedH);
            shared = Math.min(both * shareG * shareH, Math.min(g.kmers[dg], h.kmers[dh]));
            kind[0] = oneG && oneH ? GDistJaccard.COUNTED : GDistJaccard.SCALED;
        } else {
            shared = estimated(meet, g.kmers[dg], h.kmers[dh]);
            kind[0] = GDistJaccard.ESTIMATED;
        }
        for (dg++, dh++; dg < g.path.length; dg++, dh++) {
            shared += estimatedIn(g.path[dg], g.path[dg - 1], g.kmers[dg], h.kmers[dh]);
        }
        return shared;
    }

    private double share(long kmers, double carried) {
        return carried > 0 ? Math.min(1, kmers / carried) : 0;
    }

    /**
     * Returns whether the index has counts for the child subtrees of a node.
     *
     * @param node the node
     * @return whether it has
     */
    protected boolean hasCounts(SmallTaxIdNode node) {
        if (intersections == null || node.getSubNodes() == null || node.getSubNodes().length == 0) {
            return false;
        }
        SmallTaxIdNode c = countNode(node);
        return c != null && c.getSubNodes() != null && c.getSubNodes().length > 0;
    }

    /**
     * Returns the k-mers at a node that two genomes are estimated to share, taking the two as
     * independent among the k-mers the database holds there.
     *
     * @param node   the node
     * @param kmersG the k-mers of the one genome at the node
     * @param kmersH the k-mers of the other genome at the node
     * @return the estimate, at most the smaller of the two
     */
    protected double estimated(SmallTaxIdNode node, long kmersG, long kmersH) {
        long held = kmersPerNode.getLong(node.getTaxId());
        if (held <= 0) {
            return 0;
        }
        return Math.min((double) kmersG * kmersH / held, Math.min(kmersG, kmersH));
    }

    /**
     * Returns the k-mers at a node above their meeting node that two genomes are estimated to share,
     * taking the two as independent among the k-mers the child subtree holding both carries at the node,
     * where the index has counts for it, and otherwise among all the database holds there. Two close
     * genomes carry much the same of the k-mers at a node above them, which a close third genome put
     * there; among all the node holds, many of them from other subtrees, they would seem to share few.
     *
     * @param node   the node
     * @param child  the child of the node whose subtree holds both genomes
     * @param kmersG the k-mers of the one genome at the node
     * @param kmersH the k-mers of the other genome at the node
     * @return the estimate, at most the smaller of the two
     */
    protected double estimatedIn(SmallTaxIdNode node, SmallTaxIdNode child, long kmersG, long kmersH) {
        if (!hasCounts(node)) {
            return estimated(node, kmersG, kmersH);
        }
        double carried = carried(node, slotOf(node, child));
        if (carried <= 0) {
            return 0;
        }
        return Math.min(kmersG * (double) kmersH / carried, Math.min(kmersG, kmersH));
    }

    /**
     * Returns the k-mers at a node that a child subtree carries, corrected for the false positives of
     * the index: of the {@code N} k-mers at the node the index reports {@code A + p (N - A)} for a
     * subtree carrying {@code A}.
     *
     * @param node the node
     * @param slot the index of the child, or the number of children for the genomes at the node itself
     * @return the corrected count, not below zero
     */
    protected double carried(SmallTaxIdNode node, int slot) {
        double p = indexFpp;
        SmallTaxIdNode c = countNode(node);
        double counted = intersections.getIntersectionCount(c, slot, slot, false);
        double all = intersections.getKMerSum(c);
        return Math.max(0, (counted - p * all) / (1 - p));
    }

    /**
     * Returns the k-mers at a node that two different child subtrees both carry, corrected for the false
     * positives of the index. With {@code T} shared, {@code A} and {@code B} carried and {@code N} k-mers
     * at the node, the index reports
     * {@code T (1 - p)^2 + p (1 - p) (A + B) + p^2 N}.
     *
     * @param node  the node
     * @param slot1 the one child
     * @param slot2 the other child
     * @return the corrected count, not below zero
     */
    protected double shared(SmallTaxIdNode node, int slot1, int slot2) {
        double p = indexFpp;
        SmallTaxIdNode c = countNode(node);
        double counted = intersections.getIntersectionCount(c, slot1, slot2, false);
        double all = intersections.getKMerSum(c);
        double a = carried(node, slot1);
        double b = carried(node, slot2);
        return Math.max(0, (counted - p * (1 - p) * (a + b) - p * p * all) / ((1 - p) * (1 - p)));
    }
}
