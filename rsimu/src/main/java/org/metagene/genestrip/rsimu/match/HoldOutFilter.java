/*
 * Software: genestrip, module rsimu
 *
 * To the extent possible under law, the author(s) have dedicated all copyright and related and
 * neighboring rights to this software to the public domain worldwide. This software is distributed
 * without any warranty.
 *
 * You should have received a copy of the CC0 Public Domain Dedication along with this software
 * (LICENSE.txt in the module). If not, see <https://creativecommons.org/publicdomain/zero/1.0/>.
 */
package org.metagene.genestrip.rsimu.match;

import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.Map;
import java.util.Set;
import java.util.function.Predicate;

import org.metagene.genestrip.finertree.probfilter.KMerIndexFilterHelper;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Takes genomes out of a database for matching, as if they had not been entered, without building the
 * database anew.
 * <p>
 * The update of Genestrip reads every genome of the RefSeq category, entered or not. A genome that is
 * not entered therefore leaves the k-mers it shares where they are: a k-mer it shares with an entered
 * genome lies at the lowest common ancestor of all carriers either way. What changes is only what the
 * genome alone brought into the database. These are the k-mers at its own node, and the k-mers it
 * shares only with genomes that are not entered. Without it, neither would be stored.
 * <p>
 * The first are dropped exactly: every hit at the node of a held-out genome. The second are dropped
 * where the k-mer index of FT ({@code kmerindexbloom}) can tell: at the parent of a held-out genome. The
 * index records, for a k-mer stored at a node, which direct children of the node carry it, counting
 * every genome the update read. A genome that is not entered has no node of its own and is recorded as
 * the node's OTHER slot. So a k-mer at the parent is dropped when a held-out child carries it and no
 * other child does. Genomes that are not entered may carry it as well, at OTHER: without the held-out
 * genome nobody entered would have brought it. Higher up the index cannot tell entered from other
 * genomes below a child, and the k-mer is kept. The index answers yes too often by its false-positive
 * rate, so a k-mer is kept somewhat more often than it should be, and never dropped wrongly for that
 * reason.
 * <p>
 * The index has entries only at the nodes it was built for, by {@code refinementPositions} of FT; at
 * any other parent the k-mer is kept.
 */
public class HoldOutFilter implements KMerStore.LookupFilter<SmallTaxIdNode> {
    private final Set<SmallTaxIdNode> heldOut;
    private final Map<SmallTaxIdNode, SmallTaxIdNode[]> heldOutByParent;
    private final ProbFilter index;
    private final Predicate<SmallTaxIdNode> indexed;

    /**
     * Creates the filter.
     *
     * @param heldOut the nodes of the genomes taken out
     * @param index   the k-mer index of FT, built on the database
     * @param indexed whether the index has entries for k-mers stored at a node
     */
    public HoldOutFilter(Collection<SmallTaxIdNode> heldOut, ProbFilter index, Predicate<SmallTaxIdNode> indexed) {
        Set<SmallTaxIdNode> set = Collections.newSetFromMap(new IdentityHashMap<>());
        set.addAll(heldOut);
        this.heldOut = set;
        Map<SmallTaxIdNode, java.util.List<SmallTaxIdNode>> byParent = new HashMap<>();
        for (SmallTaxIdNode node : set) {
            if (node.getParent() != null) {
                byParent.computeIfAbsent(node.getParent(), p -> new java.util.ArrayList<>()).add(node);
            }
        }
        heldOutByParent = new IdentityHashMap<>();
        byParent.forEach((p, l) -> heldOutByParent.put(p, l.toArray(new SmallTaxIdNode[0])));
        this.index = index;
        this.indexed = indexed;
    }

    /**
     * Returns whether a node is that of a genome taken out.
     *
     * @param node the node
     * @return whether it is held out
     */
    public boolean isHeldOut(SmallTaxIdNode node) {
        return heldOut.contains(node);
    }

    /**
     * Decides a hit: the node the k-mer counts at, or {@code null} if the database would not hold it
     * without the genomes taken out.
     *
     * @param kmer the k-mer, in the form it is stored in
     * @param node the node it is stored at, {@code null} if it is not stored
     * @return the node, or {@code null}
     */
    @Override
    public SmallTaxIdNode accept(long kmer, SmallTaxIdNode node) {
        if (node == null) {
            return null;
        }
        if (heldOut.contains(node)) {
            return null;
        }
        SmallTaxIdNode[] held = heldOutByParent.get(node);
        if (held == null || index == null || !indexed.test(node)) {
            return node;
        }
        boolean carried = false;
        for (SmallTaxIdNode h : held) {
            if (carries(kmer, h)) {
                carried = true;
                break;
            }
        }
        if (!carried) {
            return node;
        }
        SmallTaxIdNode[] children = node.getSubNodes();
        if (children != null) {
            for (SmallTaxIdNode child : children) {
                if (!heldOut.contains(child) && carries(kmer, child)) {
                    return node;
                }
            }
        }
        return null;
    }

    /**
     * Returns whether the index says that the subtree of a child carries a k-mer stored at its parent.
     *
     * @param kmer  the k-mer
     * @param child the child
     * @return whether the index has the pair
     */
    protected boolean carries(long kmer, SmallTaxIdNode child) {
        return index.containsLong(KMerIndexFilterHelper.combine(kmer, child.getStoreIndex()));
    }
}
