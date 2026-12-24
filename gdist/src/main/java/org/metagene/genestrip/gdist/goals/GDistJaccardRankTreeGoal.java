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
import java.util.Collections;
import java.util.HashMap;
import java.util.Map;
import java.util.HashSet;
import java.util.Set;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.tax.Rank;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Gives the clusters of the tree of {@code gdjaccardtree} back the taxa of the database's tree as far as
 * it can: each node becomes the smallest taxon of the old tree holding all its genomes, with its name and
 * rank and a tax id of its own, the taxon's with {@value #PREFIX} in front: the node holds other k-mers than
 * the taxon. Above it come, as a chain, the taxa of the old tree above the taxon that hold the same genomes
 * of the new tree, as the old tree has them: those above the top taxon up to the root, for instance. Where several nodes would become the same taxon, the top one does, and those below it are
 * left without a rank ({@code NO_RANK}), keeping their names. The genomes stay as they are.
 * <p>
 * A node's genomes are among those of the node above it, so its taxon is the taxon above it or one below,
 * and the order of the ranks along a path is that of the old tree.
 *
 * @param <P> the project type
 */
public class GDistJaccardRankTreeGoal<P extends GSProject> extends ObjectGoal<SmallTaxTree, P> {
    /** Put in front of the tax id of a taxon a node becomes. */
    public static final String PREFIX = "000";

    private final ObjectGoal<Database, P> dbGoal;
    private final ObjectGoal<SmallTaxTree, P> treeGoal;
    // The tax ids given so far.
    private Set<String> given;
    // The number of genomes of the new tree below each node of the old one.
    private Map<SmallTaxIdNode, Integer> genomes;

    /**
     * Creates the goal.
     *
     * @param project  the project
     * @param key      the key of the goal
     * @param dbGoal   the goal loading the database of Genestrip, for its tree
     * @param treeGoal the goal of the tree of clusters
     * @param deps     further goals this goal depends on
     */
    @SafeVarargs
    public GDistJaccardRankTreeGoal(P project, GoalKey key, ObjectGoal<Database, P> dbGoal,
                                    ObjectGoal<SmallTaxTree, P> treeGoal, Goal<P>... deps) {
        super(project, key, append(deps, dbGoal, treeGoal));
        this.dbGoal = dbGoal;
        this.treeGoal = treeGoal;
    }

    @Override
    protected void doMakeThis() {
        SmallTaxTree old = dbGoal.get().getTaxTree();
        SmallTaxTree tree = copy(treeGoal.get());
        SmallTaxIdNode root = tree.getRoot();
        Set<SmallTaxIdNode> taken = new HashSet<>();
        taken.add(old.getRoot());
        int[] ranked = new int[1];
        given = new HashSet<>();
        Set<String> leaves = new HashSet<>();
        for (SmallTaxIdNode n : tree) {
            given.add(n.getTaxId());
            if (n.getSubNodes() == null || n.getSubNodes().length == 0) {
                leaves.add(n.getTaxId());
            }
        }
        genomes = new HashMap<>();
        countGenomes(old.getRoot(), leaves);
        SmallTaxIdNode[] subNodes = new SmallTaxIdNode[root.getSubNodes().length];
        for (int i = 0; i < subNodes.length; i++) {
            subNodes[i] = withTaxon(root.getSubNodes()[i], old, taken, ranked);
        }
        tree.setSubNodes(Collections.singletonMap(root.getTaxId(), subNodes));
        if (getLogger().isInfoEnabled()) {
            getLogger().info(ranked[0] + " clusters given a taxon of the database's tree.");
        }
        given = null;
        genomes = null;
        set(tree);
    }

    /**
     * Returns the node in place of a node of the tree of clusters, top-down: the genomes as they are, a
     * cluster as the smallest old taxon holding its genomes if no node above has become it already, and
     * otherwise without a rank.
     *
     * @param node   the node of the tree of clusters
     * @param old    the database's tree
     * @param taken  the old taxa nodes have become so far
     * @param ranked the number of clusters given a taxon so far
     * @return the node in its place
     */
    protected SmallTaxIdNode withTaxon(SmallTaxIdNode node, SmallTaxTree old, Set<SmallTaxIdNode> taken,
                                       int[] ranked) {
        SmallTaxIdNode[] children = node.getSubNodes();
        if (children == null || children.length == 0) {
            return new SmallTaxIdNode(node.getTaxId(), node.getName(), node.getRank(), null);
        }
        SmallTaxIdNode taxon = smallestTaxon(node, old);
        SmallTaxIdNode res;
        boolean mine = taxon != null && taken.add(taxon);
        SmallTaxIdNode[] newChildren = new SmallTaxIdNode[children.length];
        for (int i = 0; i < children.length; i++) {
            newChildren[i] = withTaxon(children[i], old, taken, ranked);
        }
        if (mine) {
            ranked[0]++;
            res = new SmallTaxIdNode(taxIdFor(taxon, old), taxon.getName(), taxon.getRank(), newChildren);
            int count = genomes.get(taxon);
            for (SmallTaxIdNode up = taxon.getParent(); up != null && up != old.getRoot()
                    && genomes.get(up) == count && taken.add(up); up = up.getParent()) {
                ranked[0]++;
                res = new SmallTaxIdNode(taxIdFor(up, old), up.getName(), up.getRank(), new SmallTaxIdNode[] { res });
            }
        } else {
            res = new SmallTaxIdNode(node.getTaxId(), node.getName(), Rank.NO_RANK, newChildren);
        }
        return res;
    }

    // Counts the genomes of the new tree below each node of the old one.
    private int countGenomes(SmallTaxIdNode node, Set<String> leaves) {
        int count = leaves.contains(node.getTaxId()) && (node.getSubNodes() == null || node.getSubNodes().length == 0)
                ? 1 : 0;
        if (node.getSubNodes() != null) {
            for (SmallTaxIdNode c : node.getSubNodes()) {
                count += countGenomes(c, leaves);
            }
        }
        genomes.put(node, count);
        return count;
    }

    /**
     * Returns the tax id of the node that becomes a taxon: the taxon's with {@value #PREFIX} in front, and
     * more zeros if the old tree or the new one has that one already.
     *
     * @param taxon the taxon
     * @param old   the old tree
     * @return the tax id
     */
    protected String taxIdFor(SmallTaxIdNode taxon, SmallTaxTree old) {
        String taxId = PREFIX + taxon.getTaxId();
        while (old.getNodeByTaxId(taxId) != null || given.contains(taxId)) {
            taxId = "0" + taxId;
        }
        given.add(taxId);
        return taxId;
    }

    /**
     * Returns the smallest taxon of the old tree holding all genomes below a node.
     *
     * @param node the node
     * @param old  the old tree
     * @return the taxon, or {@code null} if no genome below is in the old tree
     */
    protected SmallTaxIdNode smallestTaxon(SmallTaxIdNode node, SmallTaxTree old) {
        SmallTaxIdNode[] children = node.getSubNodes();
        if (children == null || children.length == 0) {
            return old.getNodeByTaxId(node.getTaxId());
        }
        SmallTaxIdNode res = null;
        for (SmallTaxIdNode c : children) {
            SmallTaxIdNode t = smallestTaxon(c, old);
            if (t != null) {
                res = res == null ? t : old.getLowestCommonAncestor(res, t);
            }
        }
        return res;
    }

    // A copy of the tree, as the tree of clusters is the result of another goal.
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
