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
import java.util.List;
import java.util.Locale;
import java.util.Map;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.finertree.cluster.DendrogramNode;
import org.metagene.genestrip.finertree.cluster.Similarity;
import org.metagene.genestrip.finertree.cluster.SimpleAggloClustering;
import org.metagene.genestrip.gdist.GDistConfigKey;
import org.metagene.genestrip.gdist.store.GDistDBFile;
import org.metagene.genestrip.gdist.store.GDistIsolateJaccard;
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
 * ({@link SimpleAggloClustering} of Genestrip-FT, method {@code gd.jaccardTreeMethod}). The result is a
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
    // The exact Jaccard indices of the isolates and, per isolate, its nearest genome, while the goal is made.
    private GDistIsolateJaccard isolates;
    private Map<String, Integer> nearest;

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
        try {
            isolates = (GDistIsolateJaccard) GDistDBFile.readEntry(jaccardGoal.getFile(),
                    GDistDBFile.ISOLATE_JACCARD_ENTRY);
        } catch (IOException e) {
            throw new RuntimeException(e);
        }
        nearest = isolates == null ? Collections.<String, Integer>emptyMap() : isolates.getNearest();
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
        SimpleAggloClustering.Method method = (SimpleAggloClustering.Method) configValue(
                GDistConfigKey.GD_JACCARD_TREE_METHOD);
        DendrogramNode top = new SimpleAggloClustering(method).cluster(new Similarity() {
            @Override
            public int values() {
                return genomes.size();
            }

            @Override
            public double getSimilarity(int i, int j) {
                return jaccard.get(genomes.get(i), genomes.get(j));
            }
        });

        SmallTaxIdNode root = tree.getRoot();
        int[] counter = new int[1];
        SmallTaxIdNode estimated = toNode(top, tree, jaccard, genomes, counter);
        tree.setSubNodes(Collections.singletonMap(root.getTaxId(), new SmallTaxIdNode[] { estimated }));
        if (getLogger().isInfoEnabled()) {
            getLogger().info("Tree of " + genomes.size() + " genomes estimated from the Jaccard field by " + method
                    + ", " + counter[0] + " clusters.");
        }
        isolates = null;
        nearest = null;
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
     * @return the node
     */
    protected SmallTaxIdNode toNode(DendrogramNode d, SmallTaxTree tree, GDistJaccard jaccard, List<Integer> genomes,
                                    int[] counter) {
        if (d.getChild1() == null) {
            String taxId = jaccard.getNodeTaxId(genomes.get(d.getValueIndex()));
            SmallTaxIdNode genome = tree.getNodeByTaxId(taxId);
            return new SmallTaxIdNode(taxId, genomeName(genome), Rank.GENOME, null);
        }
        String name = "J " + DF.format(d.getSimilarity());
        List<DendrogramNode> parts = new ArrayList<>();
        collectParts(d, name, parts);
        SmallTaxIdNode[] children = new SmallTaxIdNode[parts.size()];
        for (int i = 0; i < children.length; i++) {
            children[i] = toNode(parts.get(i), tree, jaccard, genomes, counter);
        }
        String taxId;
        do {
            taxId = "99" + (++counter[0]);
        } while (tree.getNodeByTaxId(taxId) != null);
        return new SmallTaxIdNode(taxId, name, Rank.REFINED, children);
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

    // The name of a genome node in the database's tree, its tax id if it has none.
    private String nearestName(String taxId) {
        SmallTaxIdNode n = dbGoal.get().getTaxTree().getNodeByTaxId(taxId);
        return n == null || n.getName() == null ? taxId : n.getName();
    }

    /**
     * Returns the name of a genome in the estimated tree: its own and that of its species, if it has one;
     * for an isolate, its own and the genome it is nearest to by {@code gdisolatejaccard}, with their
     * Jaccard index.
     *
     * @param genome the genome node in the taxonomy
     * @return the name
     */
    protected String genomeName(SmallTaxIdNode genome) {
        Integer near = nearest.get(genome.getTaxId());
        if (near != null) {
            return genome.getName() + " (nearest " + nearestName(isolates.getTaxId2(near)) + ", J "
                    + DF.format(isolates.getJaccard(near)) + ")";
        }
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
