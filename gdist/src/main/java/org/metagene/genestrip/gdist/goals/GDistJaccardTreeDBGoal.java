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

import java.io.File;
import java.util.HashMap;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.ConcurrentHashMap;

import org.metagene.genestrip.GSProject;
import org.metagene.genestrip.goals.refseq.DBGoal;
import org.metagene.genestrip.goals.refseq.RefSeqFnaFilesDownloadGoal;
import org.metagene.genestrip.make.Goal;
import org.metagene.genestrip.make.GoalKey;
import org.metagene.genestrip.make.ObjectGoal;
import org.metagene.genestrip.refseq.AccessionMap;
import org.metagene.genestrip.refseq.RefSeqCategory;
import org.metagene.genestrip.store.Database;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;
import org.metagene.genestrip.tax.TaxNodeSelection;
import org.metagene.genestrip.tax.TaxTree;
import org.metagene.genestrip.tax.TaxTree.TaxIdNode;
import org.metagene.genestrip.ExecutionContext;

/**
 * Builds a database on the tree of {@code gdjaccardranktree}: it reads the genomes again as the update of
 * Genestrip does and puts each k-mer at the lowest common ancestor, in the new tree, of the genomes that
 * carry it.
 * <p>
 * A genome read stands in the new tree for a node: a genome of the database for itself, any other genome
 * for the lowest node holding all genomes of the database below its nearest ancestor in the database's
 * tree, or for the node of that ancestor in the chain above that node if it has one. A k-mer that the
 * reading does not reach keeps its place in the same way, by its old node.
 * <p>
 * The update works on the store of the loaded database, which is therefore loaded again when next asked
 * for.
 *
 * @param <P> the project type
 */
public class GDistJaccardTreeDBGoal<P extends GSProject> extends DBGoal<P> {
    // Marks the old value of a k-mer until the reading reaches it: the new tree may hold tax ids of the
    // old one, so its values do not tell themselves apart.
    private static final String OLD = "~";

    private final ObjectGoal<SmallTaxTree, P> treeGoal;
    private final ObjectGoal<Database, P> dbGoal;

    private SmallTaxTree tree;
    // The nodes of the new tree by tax id: its own index still knows the nodes it replaced.
    private Map<String, SmallTaxIdNode> nodes;
    // The node of the new tree each node of the database's tree stands for.
    private Map<String, SmallTaxIdNode> standsFor;
    // The same for the nodes of contigs, as found.
    private Map<TaxIdNode, SmallTaxIdNode> contigStandsFor;

    /**
     * Creates the goal.
     *
     * @param project          the project
     * @param key              the key of the goal
     * @param bundle           the execution context
     * @param categoriesGoal   the goal of the categories
     * @param taxNodesGoal     the goal of the selected tax nodes
     * @param taxTreeGoal      the goal of the taxonomy
     * @param fnaFilesGoal     the goal of the RefSeq files
     * @param additionalGoal   the goal of the additional fasta files
     * @param accessionMapGoal the goal of the accession map
     * @param dbGoal           the goal loading the database of Genestrip
     * @param treeGoal         the goal of the new tree
     * @param deps             further goals this goal depends on
     */
    @SafeVarargs
    public GDistJaccardTreeDBGoal(P project, GoalKey key, ExecutionContext bundle,
                                  ObjectGoal<Set<RefSeqCategory>, P> categoriesGoal,
                                  ObjectGoal<TaxNodeSelection, P> taxNodesGoal, ObjectGoal<TaxTree, P> taxTreeGoal,
                                  RefSeqFnaFilesDownloadGoal<P> fnaFilesGoal,
                                  ObjectGoal<Map<File, TaxIdNode>, P> additionalGoal,
                                  ObjectGoal<AccessionMap, P> accessionMapGoal, ObjectGoal<Database, P> dbGoal,
                                  ObjectGoal<SmallTaxTree, P> treeGoal, Goal<P>... deps) {
        super(project, key, bundle, categoriesGoal, taxNodesGoal, taxTreeGoal, fnaFilesGoal, additionalGoal,
                accessionMapGoal, dbGoal, Goal.append(deps, treeGoal));
        this.treeGoal = treeGoal;
        this.dbGoal = dbGoal;
    }

    @Override
    protected void doMakeThis() {
        try {
            tree = treeGoal.get();
            nodes = new HashMap<>();
            for (SmallTaxIdNode n : tree) {
                nodes.put(n.getTaxId(), n);
            }
            standsFor = new HashMap<>();
            SmallTaxTree old = dbGoal.get().getTaxTree();
            lowestCover(old.getRoot());
            fillUp(old.getRoot(), tree.getRoot());
            contigStandsFor = new ConcurrentHashMap<>();
            // Every k-mer starts from its old value, marked; the store takes only values registered
            // before the update.
            KMerStore<String> store = dbGoal.get().getKmerStore();
            markOld(store);
            for (String taxId : nodes.keySet()) {
                store.getAddValueIndex(taxId);
            }

            super.doMakeThis();

            Database db = get();
            long moved = placeUnreached(db.getKmerStore());
            db.initStoreIndices();
            db.getKmerStore().invalidateNKmersPerTaxid();
            if (getLogger().isInfoEnabled()) {
                getLogger().info("Database on the tree of " + nodes.size() + " nodes built; " + moved
                        + " k-mers not reached by the genomes read placed from their old node.");
            }
        } finally {
            tree = null;
            nodes = null;
            standsFor = null;
            contigStandsFor = null;
            // The update changed the store of the loaded database.
            dbGoal.cleanThis();
        }
    }

    // The lowest node of the new tree holding all genomes of the new tree below a node of the old one, or
    // null if there are none.
    private SmallTaxIdNode lowestCover(SmallTaxIdNode oldNode) {
        SmallTaxIdNode res = null;
        SmallTaxIdNode own = nodes.get(oldNode.getTaxId());
        if (own != null && (own.getSubNodes() == null || own.getSubNodes().length == 0)) {
            res = own;
        }
        if (oldNode.getSubNodes() != null) {
            for (SmallTaxIdNode c : oldNode.getSubNodes()) {
                SmallTaxIdNode l = lowestCover(c);
                if (l != null) {
                    res = res == null ? l : tree.getLowestCommonAncestor(res, l);
                }
            }
        }
        if (res != null) {
            standsFor.put(oldNode.getTaxId(), chainNode(oldNode, res));
        }
        return res;
    }

    /**
     * Returns the node of the new tree an old taxon stands for, given the lowest node holding all its
     * genomes: the node of the taxon in the chain above that node, holding the same genomes, if there is
     * one, and otherwise that node.
     *
     * @param oldNode the old taxon
     * @param cover   the lowest node of the new tree holding all its genomes
     * @return the node it stands for
     */
    protected SmallTaxIdNode chainNode(SmallTaxIdNode oldNode, SmallTaxIdNode cover) {
        for (SmallTaxIdNode n = cover; n != null; n = n.getParent()) {
            if (n.getRank() == oldNode.getRank() && n.getName() != null && n.getName().equals(oldNode.getName())) {
                return n;
            }
            SmallTaxIdNode p = n.getParent();
            if (p == null || p.getSubNodes() == null || p.getSubNodes().length != 1) {
                break;
            }
        }
        return cover;
    }

    // Nodes without genomes below stand for what their parent stands for.
    private void fillUp(SmallTaxIdNode oldNode, SmallTaxIdNode parents) {
        SmallTaxIdNode mine = standsFor.get(oldNode.getTaxId());
        if (mine == null) {
            mine = parents;
            standsFor.put(oldNode.getTaxId(), mine);
        }
        if (oldNode.getSubNodes() != null) {
            for (SmallTaxIdNode c : oldNode.getSubNodes()) {
                fillUp(c, mine);
            }
        }
    }

    // The node of the new tree a contig's node stands for: that of its nearest ancestor in the old tree.
    private SmallTaxIdNode standsFor(TaxIdNode node) {
        SmallTaxIdNode res = contigStandsFor.get(node);
        if (res == null) {
            for (TaxIdNode n = node; n != null && res == null; n = n.getParent()) {
                res = standsFor.get(n.getTaxId());
            }
            if (res == null) {
                res = tree.getRoot();
            }
            contigStandsFor.put(node, res);
        }
        return res;
    }

    @Override
    protected String getUpdateValue(TaxTree taxTree, String oldValue, TaxIdNode node) {
        if (node == null) {
            return oldValue;
        }
        SmallTaxIdNode found = standsFor(node);
        // The first genome reaching a k-mer replaces its old value.
        SmallTaxIdNode current = oldValue.startsWith(OLD) ? null : nodes.get(oldValue);
        return (current == null ? found : tree.getLowestCommonAncestor(current, found)).getTaxId();
    }

    @Override
    protected SmallTaxTree getResultTaxTree(Database filled) {
        return tree;
    }

    // Moves every k-mer to its old value marked.
    private void markOld(KMerStore<String> store) {
        int n = store.getNValues();
        int[] target = new int[n];
        for (int i = 0; i < n; i++) {
            String v = store.getValueForIndex(i);
            target[i] = v == null ? i : store.getAddValueIndex(OLD + v);
        }
        move(store, target);
    }

    // Places the k-mers the reading did not reach, still at their old value; returns their number.
    private long placeUnreached(KMerStore<String> store) {
        int n = store.getNValues();
        int[] target = new int[n];
        for (int i = 0; i < n; i++) {
            String v = store.getValueForIndex(i);
            if (v == null || !v.startsWith(OLD)) {
                target[i] = i;
            } else {
                SmallTaxIdNode s = standsFor.get(v.substring(OLD.length()));
                target[i] = store.getAddValueIndex((s == null ? tree.getRoot() : s).getTaxId());
            }
        }
        return move(store, target);
    }

    // Moves the k-mers of each value index to its target; returns the number moved.
    private long move(KMerStore<String> store, int[] target) {
        long[] moved = new long[1];
        store.visit(new KMerStore.IndexedKMerStoreVisitor<String>() {
            @Override
            public void nextValue(KMerStore<String> s, long kmer, int index, long pos) {
                if (target[index] != index) {
                    s.setIndexAtPosition(pos, target[index]);
                    moved[0]++;
                }
            }
        });
        return moved[0];
    }
}
