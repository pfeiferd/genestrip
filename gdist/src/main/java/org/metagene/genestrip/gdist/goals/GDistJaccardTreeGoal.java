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
package org.metagene.genestrip.gdist.goals;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.ArrayList;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Locale;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.finertree.cluster.DendrogramNode;
import org.metagene.genestrip.finertree.cluster.Similarity;
import org.metagene.genestrip.finertree.cluster.SimpleAggloClustering;
import org.metagene.genestrip.GSConfigKey;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.jaccard.DendrogramRooting;
import org.metagene.genestrip.gdist.jaccard.NeighbourJoining;
import org.metagene.genestrip.gdist.jaccard.TreeMethod;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistJaccard;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.SmallTaxTree;

/**
 * Estimates a tree of the genomes of the database from the Jaccard field by agglomerative clustering
 * ({@link SimpleAggloClustering} of Genestrip-FT, or {@link NeighbourJoining}; {@code gd.jaccardTreeMethod}). The result is a
 * tree only, with no k-mers: k-mers at the inner nodes of the taxonomy have no place in it without
 * counting anew which genomes carry them. Below the root the clusters, named by the Jaccard index at which their parts merge, and below them
 * the genomes, named by their accession and their species. Drawn by {@code gdjaccardtreesvg}.
 * <p>
 * The genomes are those of the Jaccard field that sit at a genome node, one per node.
 *
 * @param <P> the project type
 */
public class GDistJaccardTreeGoal<P extends GSProject> extends ObjectGoal<SmallTaxTree, P> {
    private static final DecimalFormat DF = new DecimalFormat("0.000", new DecimalFormatSymbols(Locale.US));

    private final ObjectGoal<Database, P> dbGoal;
    private final GDistJaccardGoal<P> jaccardGoal;

    /**
     * Creates the goal.
     *
     * @param project     the project
     * @param key         the key of the goal
     * @param dbGoal      the goal loading the database of Genestrip
     * @param jaccardGoal the goal of the Jaccard field
     * @param deps        further goals this goal depends on
     */
    @SafeVarargs
    public GDistJaccardTreeGoal(P project, GoalKey key, ObjectGoal<Database, P> dbGoal,
                                GDistJaccardGoal<P> jaccardGoal, Goal<P>... deps) {
        super(project, key, append(deps, dbGoal, jaccardGoal));
        this.dbGoal = dbGoal;
        this.jaccardGoal = jaccardGoal;
    }

    @Override
    protected void doMakeThis() {
        GDistJaccard jaccard;
        try {
            jaccard = (GDistJaccard) GDistDBFile.readEntry(jaccardGoal.getFile(), GDistDBFile.JACCARD_ENTRY);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
        if (jaccard == null) {
            throw new IllegalStateException("No Jaccard field in " + jaccardGoal.getFile());
        }

        SmallTaxTree tree = copy(dbGoal.get().getTaxTree());

        // The genomes: those of the field at a genome node, one per node.
        List<Integer> genomes = new ArrayList<>();
        for (int g = 0; g < jaccard.getGenomes(); g++) {
            SmallTaxIdNode node = tree.getNodeByTaxId(jaccard.getNodeTaxId(g));
            if (node != null && node.getRankOrdinal() == Rank.GENOME.ordinal() && jaccard.getIndexAtNode(g) == 0) {
                genomes.add(g);
            }
        }
        if (genomes.size() < 2) {
            throw new IllegalStateException("Fewer than two genomes at genome nodes in the Jaccard field");
        }
        TreeMethod method = (TreeMethod) configValue(GDistConfigKey.GD_JACCARD_TREE_METHOD);
        SimpleAggloClustering clusterer = method == TreeMethod.NJ ? new NeighbourJoining()
                : new SimpleAggloClustering(method.getLinkage());
        // Neighbour joining works on the distances; a linkage on the indices themselves.
        boolean asDistances = clusterer.isDistances();
        int k = intConfigValue(GSConfigKey.KMER_SIZE);
        Similarity similarity = new Similarity() {
            @Override
            public int values() {
                return genomes.size();
            }

            @Override
            public double getSimilarity(int i, int j) {
                double value = jaccard.get(genomes.get(i), genomes.get(j));
                return asDistances ? distance(value, k) : value;
            }
        };
        DendrogramNode top = clusterer.cluster(similarity);
        if (!clusterer.isRooted()) {
            // The clustering gives the shape only; the taxonomy says which edge the tree hangs from.
            top = new DendrogramRooting(similarity, asDistances).root(top, groupsOf(tree, jaccard, genomes));
        }

        SmallTaxIdNode root = tree.getRoot();
        int[] counter = new int[1];
        SmallTaxIdNode estimated = toNode(top, tree, jaccard, genomes, counter, asDistances);
        tree.setSubNodes(Collections.singletonMap(root.getTaxId(), new SmallTaxIdNode[] { estimated }));
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Tree of " + genomes.size() + " genomes estimated from the Jaccard field by " + method
                    + ", " + counter[0] + " clusters.");
        }
        set(tree);
    }

    /**
     * Turns a node of the dendrogram into a node of the tree: a genome node for a genome, a node of rank
     * {@code REFINED} for a cluster.
     *
     * @param d       the node of the dendrogram
     * @param tree    the tree, for the names of the genomes and to keep the new tax ids unique
     * @param jaccard the Jaccard field
     * @param genomes the genomes of the dendrogram, as genomes of the field
     * @param counter the number of clusters made so far
     * @param asDistances whether the clustering worked on distances, which the names of the clusters say
     * @return the node
     */
    protected SmallTaxIdNode toNode(DendrogramNode d, SmallTaxTree tree, GDistJaccard jaccard, List<Integer> genomes,
                                    int[] counter, boolean asDistances) {
        if (d.getChild1() == null) {
            String taxId = jaccard.getNodeTaxId(genomes.get(d.getValueIndex()));
            SmallTaxIdNode genome = tree.getNodeByTaxId(taxId);
            return new SmallTaxIdNode(taxId, genomeName(genome), Rank.GENOME, null);
        }
        String name = (asDistances ? "d " : "J ") + DF.format(d.getSimilarity());
        List<DendrogramNode> parts = new ArrayList<>();
        collectParts(d, name, parts);
        SmallTaxIdNode[] children = new SmallTaxIdNode[parts.size()];
        for (int i = 0; i < children.length; i++) {
            children[i] = toNode(parts.get(i), tree, jaccard, genomes, counter, asDistances);
        }
        String taxId;
        do {
            taxId = "99" + (++counter[0]);
        } while (tree.getNodeByTaxId(taxId) != null);
        return new SmallTaxIdNode(taxId, name, Rank.REFINED, children);
    }

    /**
     * Returns the taxonomic group of each genome, for rooting a tree the clustering leaves unrooted: the
     * child of the node at which all the genomes meet that each of them sits below. Genomes of one group
     * are those the reference collection holds together at the top of the collection's own tree, so an
     * edge splitting a group is a poor place for a root.
     *
     * @param tree    the tree of the database
     * @param jaccard the Jaccard field
     * @param genomes the genomes of the field being clustered
     * @return the group of each genome, by its index among them
     */
    protected int[] groupsOf(SmallTaxTree tree, GDistJaccard jaccard, List<Integer> genomes) {
        SmallTaxIdNode meet = null;
        List<SmallTaxIdNode> nodes = new ArrayList<>();
        for (int g : genomes) {
            SmallTaxIdNode node = tree.getNodeByTaxId(jaccard.getNodeTaxId(g));
            nodes.add(node);
            if (node != null) {
                meet = meet == null ? node : tree.getLowestCommonAncestor(meet, node);
            }
        }
        int[] res = new int[genomes.size()];
        Map<SmallTaxIdNode, Integer> groups = new IdentityHashMap<>();
        for (int i = 0; i < res.length; i++) {
            res[i] = -1;
            for (SmallTaxIdNode n = nodes.get(i); n != null && n != meet; n = n.getParent()) {
                if (n.getParent() == meet) {
                    res[i] = groups.computeIfAbsent(n, x -> groups.size());
                }
            }
        }
        return res;
    }

    /**
     * Returns the evolutionary distance of a Jaccard index, {@code 1 - j^(1/k)}, as {@code gdjaccardcsv}
     * gives it.
     *
     * @param jaccard the index
     * @param k       the length of the k-mers
     * @return the distance
     */
    protected double distance(double jaccard, int k) {
        return 1 - Math.pow(Math.max(0, Math.min(1, jaccard)), 1.0 / k);
    }

    /**
     * Collects the parts a cluster merges, taking in those of a cluster below it that merges at the same
     * Jaccard index as shown: merges the shown index cannot tell apart, above all those of clusters that
     * share no k-mers, would otherwise stack up in an arbitrary order.
     *
     * @param d     the cluster
     * @param name  the name of the cluster, with its index as shown
     * @param parts the parts collected
     */
    protected void collectParts(DendrogramNode d, String name, List<DendrogramNode> parts) {
        for (DendrogramNode c : new DendrogramNode[] { d.getChild1(), d.getChild2() }) {
            if (c.getChild1() != null && name.equals("J " + DF.format(c.getSimilarity()))) {
                collectParts(c, name, parts);
            } else {
                parts.add(c);
            }
        }
    }

    /**
     * Returns the name of a genome in the estimated tree: its own and that of its species, if it has one.
     *
     * @param genome the genome node in the taxonomy
     * @return the name
     */
    protected String genomeName(SmallTaxIdNode genome) {
        for (SmallTaxIdNode n = genome.getParent(); n != null; n = n.getParent()) {
            if (n.getRankOrdinal() == Rank.SPECIES.ordinal()) {
                return genome.getName() + " (" + n.getName() + ")";
            }
        }
        return genome.getName();
    }

    // A copy of the tree, as the database's own is shared with other goals.
    private SmallTaxTree copy(SmallTaxTree tree) {
        try {
            ByteArrayOutputStream bytes = new ByteArrayOutputStream();
            try (ObjectOutputStream out = new ObjectOutputStream(bytes)) {
                out.writeObject(tree);
            }
            try (ObjectInputStream in = new ObjectInputStream(new ByteArrayInputStream(bytes.toByteArray()))) {
                return (SmallTaxTree) in.readObject();
            }
        } catch (IOException | ClassNotFoundException e) {
            throw new RuntimeException(e);
        }
    }
}
