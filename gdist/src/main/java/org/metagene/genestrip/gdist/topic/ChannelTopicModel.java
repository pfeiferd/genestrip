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
package org.metagene.genestrip.gdist.topic;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

import it.unimi.dsi.fastutil.ints.Int2DoubleMap;
import it.unimi.dsi.fastutil.ints.Int2DoubleOpenHashMap;
import it.unimi.dsi.fastutil.objects.Object2LongMap;

/**
 * What the topic model with binomial channels takes from a database: the tree, the k-mers held per node,
 * the rows of the genomes and the Jaccard field, and from them the rows of the topics. Built once per
 * database; {@link ChannelTopicFit} fits it to the counts of a sample.
 * <p>
 * A genome topic is a genome with a row of the topic model that sits at a genome node. Its row
 * {@code p(n|g)} is its k-mers per node over all its k-mers. Its field row, where its bleed-through and
 * errors land, is {@code sum_g' w(g,g') p(n|g')} with {@code w(g,g')} the Jaccard index normalised over
 * {@code g'}. An unknown member topic sits at an inner node {@code A} of the taxonomy that has genomes
 * below it, not at a node Genestrip-FT inserts (ranks {@code REFINED} and {@code OTHER}). Its level is
 * {@code A} and the inserted nodes below it down to the next taxa. At its level and above, its row is the
 * mean row of the genomes below {@code A}; below its level, it is the mean field row of those genomes.
 * The inserted nodes stay nodes of the rows.
 */
public class ChannelTopicModel {
    private final SmallTaxIdNode[] nodes;
    private final int[] parent;
    private final int[][] kids;
    private final boolean[] inserted;
    private final double[] dbKMers;
    // Euler tour: n is at or below a iff tin[a] <= tin[n] <= tout[a].
    private final int[] tin;
    private final int[] tout;
    // Nodes from the deepest up.
    private final int[] bottomUp;

    private final int genomeCount;
    private final int[] genomeLeaf;
    private final int[] genomeIndexAtNode;
    private final Row[] genomeRows;
    private final Row[] fieldRows;
    // The Jaccard field, kept for the pair rows, which not every form asks for.
    private final GDistJaccard jaccard;
    private Row[] pairRows;

    private final int[] inner;
    private final Map<Integer, int[]> members;
    private final Map<Integer, int[]> levels;
    private final Map<Integer, AncestorRows> ancestorRows;
    // All rows of the update, for the hold of a topic: the node of each, its k-mers per node of its path
    // and the node of its species (or its own node if it has none).
    private final int[] allNode;
    private final double[][] allKMers;
    private final int[] allSpecies;
    private final Map<Integer, Double> holds;
    private final Map<SmallTaxIdNode, Integer> indexOf;

    /**
     * Builds the model.
     *
     * @param tree         the tree of the database
     * @param kmersPerNode the k-mers the database holds per tax id
     * @param rows         the rows of the topic model: per tax id of a node, one row per genome sitting
     *                     there, each the k-mers held at the nodes of its path, the node itself first
     * @param jaccard      the Jaccard field of the genomes, or {@code null} for none
     */
    public ChannelTopicModel(SmallTaxTree tree, Object2LongMap<String> kmersPerNode, Map<String, long[][]> rows,
                      GDistJaccard jaccard) {
        List<SmallTaxIdNode> list = new ArrayList<>();
        for (SmallTaxIdNode node : tree) {
            list.add(node);
        }
        int n = list.size();
        nodes = list.toArray(new SmallTaxIdNode[0]);
        indexOf = new IdentityHashMap<>();
        for (int i = 0; i < n; i++) {
            indexOf.put(nodes[i], i);
        }
        parent = new int[n];
        inserted = new boolean[n];
        dbKMers = new double[n];
        List<List<Integer>> kidLists = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            kidLists.add(new ArrayList<>());
        }
        int root = -1;
        for (int i = 0; i < n; i++) {
            SmallTaxIdNode p = nodes[i].getParent();
            Integer pi = p == null ? null : indexOf.get(p);
            parent[i] = pi == null ? -1 : pi;
            if (pi != null) {
                kidLists.get(pi).add(i);
            } else if (root < 0) {
                root = i;
            }
            int rank = nodes[i].getRankOrdinal();
            inserted[i] = rank == Rank.REFINED.ordinal() || rank == Rank.OTHER.ordinal();
            dbKMers[i] = kmersPerNode == null ? 0 : kmersPerNode.getLong(nodes[i].getTaxId());
        }
        kids = new int[n][];
        for (int i = 0; i < n; i++) {
            kids[i] = kidLists.get(i).stream().mapToInt(Integer::intValue).toArray();
        }
        tin = new int[n];
        tout = new int[n];
        bottomUp = new int[n];
        eulerTour();

        // The genome topics: the rows at genome nodes.
        List<Integer> leaves = new ArrayList<>();
        List<Integer> atNode = new ArrayList<>();
        List<Row> genomeRowList = new ArrayList<>();
        for (Map.Entry<String, long[][]> e : new TreeMap<>(rows).entrySet()) {
            SmallTaxIdNode node = tree.getNodeByTaxId(e.getKey());
            Integer leaf = node == null ? null : indexOf.get(node);
            if (leaf == null || node.getRankOrdinal() != Rank.GENOME.ordinal()) {
                continue;
            }
            long[][] nodeRows = e.getValue();
            for (int r = 0; r < nodeRows.length; r++) {
                Int2DoubleOpenHashMap kappa = new Int2DoubleOpenHashMap();
                int at = leaf;
                for (int d = 0; d < nodeRows[r].length && at >= 0; d++, at = parent[at]) {
                    if (nodeRows[r][d] != 0) {
                        kappa.addTo(at, nodeRows[r][d]);
                    }
                }
                leaves.add(leaf);
                atNode.add(r);
                genomeRowList.add(new Row(kappa));
            }
        }
        genomeCount = leaves.size();
        genomeLeaf = leaves.stream().mapToInt(Integer::intValue).toArray();
        genomeIndexAtNode = atNode.stream().mapToInt(Integer::intValue).toArray();
        genomeRows = genomeRowList.toArray(new Row[0]);
        this.jaccard = jaccard;
        fieldRows = computeFieldRows(jaccard);

        // The unknown members: inner nodes of the taxonomy with genomes below.
        Map<Integer, List<Integer>> memberLists = new HashMap<>();
        for (int g = 0; g < genomeCount; g++) {
            for (int a = parent[genomeLeaf[g]]; a >= 0; a = parent[a]) {
                if (!inserted[a]) {
                    memberLists.computeIfAbsent(a, x -> new ArrayList<>()).add(g);
                }
            }
        }
        members = new HashMap<>();
        levels = new HashMap<>();
        for (Map.Entry<Integer, List<Integer>> e : memberLists.entrySet()) {
            members.put(e.getKey(), e.getValue().stream().mapToInt(Integer::intValue).toArray());
            levels.put(e.getKey(), level(e.getKey()));
        }
        inner = members.keySet().stream().mapToInt(Integer::intValue).sorted().toArray();
        ancestorRows = new HashMap<>();

        List<Integer> nodeList = new ArrayList<>();
        List<double[]> kmerList = new ArrayList<>();
        List<Integer> speciesList = new ArrayList<>();
        for (Map.Entry<String, long[][]> e : new TreeMap<>(rows).entrySet()) {
            SmallTaxIdNode node = tree.getNodeByTaxId(e.getKey());
            Integer at = node == null ? null : indexOf.get(node);
            if (at == null) {
                continue;
            }
            int species = at;
            for (int a = at; a >= 0; a = parent[a]) {
                if (nodes[a].getRankOrdinal() == Rank.SPECIES.ordinal()) {
                    species = a;
                    break;
                }
            }
            for (long[] row : e.getValue()) {
                double[] k = new double[row.length];
                for (int d = 0; d < row.length; d++) {
                    k[d] = row[d];
                }
                nodeList.add(at);
                kmerList.add(k);
                speciesList.add(species);
            }
        }
        allNode = nodeList.stream().mapToInt(Integer::intValue).toArray();
        allKMers = kmerList.toArray(new double[0][]);
        allSpecies = speciesList.stream().mapToInt(Integer::intValue).toArray();
        holds = new HashMap<>();
    }

    /**
     * Returns the hold of a topic at a node: the k-mers one organism of it contributes, the divisor of its
     * abundance. A genome {@code h} at or below the node contributes {@code rho_h(m)}, its k-mers at the
     * node and above, and at the inserted nodes of the level of an inner node. The hold is the mean over
     * the species below the node of {@code sum_h rho_h^2 / sum_h rho_h} over the genomes of the species,
     * every genome of the update counted; a genome without a species above it is a species of its own.
     * At a genome node it is the genome's k-mers.
     *
     * @param m the node
     * @return the hold, 0 if no genome lies below the node
     */
    public synchronized double getHold(int m) {
        Double res = holds.get(m);
        if (res == null) {
            res = computeHold(m);
            holds.put(m, res);
        }
        return res;
    }

    private double computeHold(int m) {
        boolean[] counted = new boolean[nodes.length];
        for (int x = m; x >= 0; x = parent[x]) {
            counted[x] = true;
        }
        int[] level = levels.get(m);
        if (level != null) {
            for (int x : level) {
                counted[x] = true;
            }
        }
        Map<Integer, double[]> bySpecies = new HashMap<>();
        for (int r = 0; r < allNode.length; r++) {
            if (!isAtOrBelow(allNode[r], m)) {
                continue;
            }
            double rho = 0;
            int at = allNode[r];
            for (int d = 0; d < allKMers[r].length && at >= 0; d++, at = parent[at]) {
                if (counted[at]) {
                    rho += allKMers[r][d];
                }
            }
            // A species above m: all genomes below m are of one species.
            int species = isAtOrBelow(allSpecies[r], m) ? allSpecies[r] : m;
            double[] sums = bySpecies.computeIfAbsent(species, x -> new double[2]);
            sums[0] += rho * rho;
            sums[1] += rho;
        }
        double sum = 0;
        int count = 0;
        for (double[] sums : bySpecies.values()) {
            if (sums[1] > 0) {
                sum += sums[0] / sums[1];
                count++;
            }
        }
        return count == 0 ? 0 : sum / count;
    }

    private void eulerTour() {
        int clock = 0;
        // Iterative depth-first search; nodes leave the stack in post order, which is bottom up.
        for (int r = 0; r < nodes.length; r++) {
            if (parent[r] >= 0) {
                continue;
            }
            int[] stack = new int[nodes.length];
            int[] next = new int[nodes.length];
            int top = 0;
            stack[0] = r;
            tin[r] = clock++;
            while (top >= 0) {
                int v = stack[top];
                if (next[top] < kids[v].length) {
                    int c = kids[v][next[top]++];
                    stack[++top] = c;
                    next[top] = 0;
                    tin[c] = clock++;
                } else {
                    tout[v] = clock - 1;
                    top--;
                }
            }
        }
        // Bottom up: by depth, the deepest first.
        int[] depth = new int[nodes.length];
        Integer[] order = new Integer[nodes.length];
        for (int i = 0; i < nodes.length; i++) {
            int d = 0;
            for (int a = parent[i]; a >= 0; a = parent[a]) {
                d++;
            }
            depth[i] = d;
            order[i] = i;
        }
        java.util.Arrays.sort(order, (x, y) -> Integer.compare(depth[y], depth[x]));
        for (int i = 0; i < nodes.length; i++) {
            bottomUp[i] = order[i];
        }
    }

    /**
     * Returns the pair row of a genome: at every node, the weight $w(g,g')$ of the genomes $g'$ whose
     * lowest common ancestor with $g$ that node is, summed. It says where the sequence a genome shares
     * with its relatives is kept, so what travels the field from $g$ can be credited by it. The rows
     * are built when first asked for, since only the pair form of the model needs them.
     *
     * @param g the genome
     * @return the row, which sums to one where the genome has a field
     */
    public synchronized Row getPairRow(int g) {
        if (pairRows == null) {
            pairRows = computePairRows();
        }
        return pairRows[g];
    }

    /**
     * Returns the weights $w(g,g')$ of the field of a genome over all genomes, which sum to one, or all
     * zero where the genome has no field.
     *
     * @param g the genome
     * @return the weights, zero at the genome itself
     */
    public double[] getFieldWeights(int g) {
        double[] w = new double[genomeCount];
        int jg = jaccard == null ? -1 : jaccard.getGenome(nodes[genomeLeaf[g]].getTaxId(), genomeIndexAtNode[g]);
        if (jg < 0) {
            return w;
        }
        double sum = 0;
        for (int h = 0; h < genomeCount; h++) {
            if (h != g) {
                int jh = jaccard.getGenome(nodes[genomeLeaf[h]].getTaxId(), genomeIndexAtNode[h]);
                if (jh >= 0) {
                    w[h] = jaccard.get(jg, jh);
                    sum += w[h];
                }
            }
        }
        for (int h = 0; h < genomeCount && sum > 0; h++) {
            w[h] /= sum;
        }
        return w;
    }

    /**
     * Returns the lowest node holding two genomes.
     *
     * @param g the one genome
     * @param h the other
     * @return the node
     */
    public int getMeetingNode(int g, int h) {
        return meetingNode(genomeLeaf[g], genomeLeaf[h]);
    }

    // The pair rows of all genomes.
    private Row[] computePairRows() {
        Row[] res = new Row[genomeCount];
        int[] jIndex = new int[genomeCount];
        for (int g = 0; g < genomeCount; g++) {
            jIndex[g] = jaccard == null ? -1 : jaccard.getGenome(nodes[genomeLeaf[g]].getTaxId(),
                    genomeIndexAtNode[g]);
        }
        for (int g = 0; g < genomeCount; g++) {
            Int2DoubleOpenHashMap row = new Int2DoubleOpenHashMap();
            if (jIndex[g] >= 0) {
                double sum = 0;
                double[] w = new double[genomeCount];
                for (int h = 0; h < genomeCount; h++) {
                    if (h != g && jIndex[h] >= 0) {
                        w[h] = jaccard.get(jIndex[g], jIndex[h]);
                        sum += w[h];
                    }
                }
                if (sum > 0) {
                    for (int h = 0; h < genomeCount; h++) {
                        if (w[h] > 0) {
                            row.addTo(meetingNode(genomeLeaf[g], genomeLeaf[h]), w[h] / sum);
                        }
                    }
                }
            }
            res[g] = new Row(row);
        }
        return res;
    }

    /**
     * Returns the lowest node holding two nodes, where the database keeps what the two share.
     *
     * @param a the one node
     * @param b the other
     * @return the node
     */
    protected int meetingNode(int a, int b) {
        int x = a;
        while (x >= 0 && !isAtOrBelow(b, x)) {
            x = parent[x];
        }
        return x < 0 ? a : x;
    }

    // The field row of every genome: sum_g' w(g,g') p(n|g'), with w the Jaccard index normalised over g'.
    private Row[] computeFieldRows(GDistJaccard jaccard) {
        Row[] res = new Row[genomeCount];
        int[] jIndex = new int[genomeCount];
        for (int g = 0; g < genomeCount; g++) {
            jIndex[g] = jaccard == null ? -1 : jaccard.getGenome(nodes[genomeLeaf[g]].getTaxId(), genomeIndexAtNode[g]);
        }
        for (int g = 0; g < genomeCount; g++) {
            Int2DoubleOpenHashMap field = new Int2DoubleOpenHashMap();
            if (jIndex[g] >= 0) {
                double sum = 0;
                double[] w = new double[genomeCount];
                for (int h = 0; h < genomeCount; h++) {
                    if (h != g && jIndex[h] >= 0) {
                        w[h] = jaccard.get(jIndex[g], jIndex[h]);
                        sum += w[h];
                    }
                }
                if (sum > 0) {
                    for (int h = 0; h < genomeCount; h++) {
                        if (w[h] > 0) {
                            Row p = genomeRows[h];
                            if (p.sum <= 0) {
                                continue;
                            }
                            double f = w[h] / sum / p.sum;
                            for (int k = 0; k < p.nodes.length; k++) {
                                field.addTo(p.nodes[k], f * p.values[k]);
                            }
                        }
                    }
                }
            }
            res[g] = new Row(field);
        }
        return res;
    }

    // A and the inserted nodes below it down to the next taxa.
    private int[] level(int a) {
        List<Integer> res = new ArrayList<>();
        res.add(a);
        for (int i = 0; i < res.size(); i++) {
            for (int c : kids[res.get(i)]) {
                if (inserted[c]) {
                    res.add(c);
                }
            }
        }
        return res.stream().mapToInt(Integer::intValue).toArray();
    }

    /**
     * Returns the rows of the unknown member at an inner node, computed once.
     *
     * @param a the node
     * @return the rows
     */
    public synchronized AncestorRows getAncestorRows(int a) {
        AncestorRows res = ancestorRows.get(a);
        if (res == null) {
            res = computeAncestorRows(a);
            ancestorRows.put(a, res);
        }
        return res;
    }

    private AncestorRows computeAncestorRows(int a) {
        int[] mm = members.get(a);
        boolean[] atLevelOrAbove = new boolean[nodes.length];
        for (int x = a; x >= 0; x = parent[x]) {
            atLevelOrAbove[x] = true;
        }
        for (int x : levels.get(a)) {
            atLevelOrAbove[x] = true;
        }
        Int2DoubleOpenHashMap up = new Int2DoubleOpenHashMap();
        Int2DoubleOpenHashMap down = new Int2DoubleOpenHashMap();
        Int2DoubleOpenHashMap errors = new Int2DoubleOpenHashMap();
        for (int g : mm) {
            Row kappa = genomeRows[g];
            for (int k = 0; k < kappa.nodes.length; k++) {
                if (atLevelOrAbove[kappa.nodes[k]]) {
                    up.addTo(kappa.nodes[k], kappa.values[k]);
                }
            }
            Row field = fieldRows[g];
            for (int k = 0; k < field.nodes.length; k++) {
                int x = field.nodes[k];
                errors.addTo(x, field.values[k] / mm.length);
                if (!atLevelOrAbove[x] && isAtOrBelow(x, a)) {
                    down.addTo(x, field.values[k]);
                }
            }
        }
        return new AncestorRows(new Row(up).normalized(), new Row(down).normalized(), new Row(errors));
    }

    /**
     * Returns whether a node is at or below another.
     *
     * @param n the node
     * @param a the other node
     * @return whether it is
     */
    public boolean isAtOrBelow(int n, int a) {
        return tin[a] <= tin[n] && tin[n] <= tout[a];
    }

    public int getNodeCount() {
        return nodes.length;
    }

    /**
     * Returns whether a node was inserted by a refinement of the tree rather than being a taxon.
     *
     * @param i the node
     * @return whether it was inserted
     */
    public boolean isInserted(int i) {
        return inserted[i];
    }

    public SmallTaxIdNode getNode(int i) {
        return nodes[i];
    }

    /**
     * Returns the index of a node.
     *
     * @param node the node
     * @return its index, or -1 if it is not in the tree
     */
    public int getIndex(SmallTaxIdNode node) {
        Integer i = indexOf.get(node);
        return i == null ? -1 : i;
    }

    public int getParent(int i) {
        return parent[i];
    }

    public int[] getKids(int i) {
        return kids[i];
    }

    public double getDbKMers(int i) {
        return dbKMers[i];
    }

    public int[] getBottomUp() {
        return bottomUp;
    }

    public int getGenomeCount() {
        return genomeCount;
    }

    public int getGenomeLeaf(int g) {
        return genomeLeaf[g];
    }

    public int getGenomeIndexAtNode(int g) {
        return genomeIndexAtNode[g];
    }

    /**
     * Returns the row {@code p(n|g)} of a genome, its k-mers per node, not normalised.
     *
     * @param g the genome
     * @return the row
     */
    public Row getGenomeRow(int g) {
        return genomeRows[g];
    }

    /**
     * Returns the field row of a genome, normalised to one where it has a field.
     *
     * @param g the genome
     * @return the row
     */
    public Row getFieldRow(int g) {
        return fieldRows[g];
    }

    /**
     * Returns the inner nodes that can have an unknown member, ascending.
     *
     * @return the nodes
     */
    public int[] getInner() {
        return inner;
    }

    public int[] getMembers(int a) {
        return members.get(a);
    }

    public int[] getLevel(int a) {
        return levels.get(a);
    }

    /**
     * A sparse row over the nodes.
     */
    public static final class Row {
        private final int[] nodes;
        private final double[] values;
        private final double sum;

        Row(Int2DoubleMap map) {
            int[] keys = map.keySet().toIntArray();
            java.util.Arrays.sort(keys);
            nodes = keys;
            values = new double[keys.length];
            double s = 0;
            for (int i = 0; i < keys.length; i++) {
                values[i] = map.get(keys[i]);
                s += values[i];
            }
            sum = s;
        }

        private Row(int[] nodes, double[] values, double sum) {
            this.nodes = nodes;
            this.values = values;
            this.sum = sum;
        }

        Row normalized() {
            if (sum <= 0) {
                return this;
            }
            double[] v = new double[values.length];
            for (int i = 0; i < v.length; i++) {
                v[i] = values[i] / sum;
            }
            return new Row(nodes, v, 1);
        }

        public int size() {
            return nodes.length;
        }

        public int node(int k) {
            return nodes[k];
        }

        public double value(int k) {
            return values[k];
        }

        public double sum() {
            return sum;
        }

        /**
         * Returns the value at a node.
         *
         * @param node the node
         * @return the value, 0 if the row has none there
         */
        public double get(int node) {
            int k = java.util.Arrays.binarySearch(nodes, node);
            return k >= 0 ? values[k] : 0;
        }
    }

    /**
     * The rows of an unknown member: at its level and above, below its level, and of its errors.
     */
    public static final class AncestorRows {
        private final Row up;
        private final Row down;
        private final Row errors;

        AncestorRows(Row up, Row down, Row errors) {
            this.up = up;
            this.down = down;
            this.errors = errors;
        }

        public Row getUp() {
            return up;
        }

        public Row getDown() {
            return down;
        }

        public Row getErrors() {
            return errors;
        }
    }
}
