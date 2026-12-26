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
import java.util.IdentityHashMap;
import java.util.Map;
import java.util.Set;
import java.util.function.Predicate;

import org.metagene.genestrip.finertree.goals.AbstractKMerIndexGoal;
import org.metagene.genestrip.finertree.index.BloomChildIndex;
import org.metagene.genestrip.finertree.index.ChildIndex;
import org.metagene.genestrip.probfilter.ProbFilter;
import org.metagene.genestrip.store.KMerStore;
import org.metagene.genestrip.tax.SmallTaxTree.SmallTaxIdNode;

/**
 * Takes genomes out of a database for matching, as if it had been built without them, without building
 * it anew.
 * <p>
 * Without a held-out genome, a k-mer it carries lies at the lowest common ancestor of its other
 * carriers, or is not stored at all if there are none. A hit at the node of a held-out genome is
 * dropped. A hit at a node above is decided by the k-mer index of FT ({@code kmerindexbloom}), which
 * records, for a k-mer stored at a node, which direct children of the node carry it, and as OTHER the
 * genomes that sit at the node itself or come from outside its subtree. A child counts as held out if
 * every leaf below it is. If a held-out child carries the k-mer:
 * <ul>
 * <li>no other child carries it: it is dropped, nothing left would have brought it in;</li>
 * <li>one other child carries it and OTHER does not: it is moved to that child, and down a chain of
 * single children, which is where it lies without the held-out genomes if the carriers below that child
 * meet there. This is the bleed-through of an organism the database does not hold;</li>
 * <li>otherwise it stays where it is.</li>
 * </ul>
 * This takes a genome out of the update as well, and so matches a database whose update reads the
 * entered genomes only ({@code refseq.updateScope=ownTaxaOnly} with every genome of the selected taxa
 * entered). Where the update reads more, genomes that are not entered are recorded as OTHER, and a
 * k-mer they share stays above, as it would. Within the child a k-mer is moved to, the index cannot tell
 * whether its carriers meet further down, so there it may stay higher than it would. The index answers
 * yes too often by its false-positive rate, so a k-mer is moved or dropped somewhat less often than it
 * should be.
 * <p>
 * The index has entries only at the nodes it was built for, by {@code refinementPositions} of FT; at
 * any other node a hit is kept.
 */
public class HoldOutFilter implements KMerStore.LookupFilter<SmallTaxIdNode> {
    private final Set<SmallTaxIdNode> heldOut;
    // The strict ancestors of held-out genomes: the nodes a hit can be moved down from or dropped at.
    private final Set<SmallTaxIdNode> ancestors;
    // Per node asked about, whether every leaf below it is held out.
    private final Map<SmallTaxIdNode, Boolean> heldSubtree;
    // The k-mer index of FT, asked in any order; null without one.
    private final ChildIndex.Pass index;
    // An unfiltered view of the store, for the positions of the k-mers, if the index needs them.
    private final KMerStore<SmallTaxIdNode> positions;
    private final Predicate<SmallTaxIdNode> indexed;

    /**
     * Creates the filter.
     *
     * @param heldOut the nodes of the genomes taken out
     * @param index   the k-mer index of FT, built on the database
     * @param indexed whether the index has entries for k-mers stored at a node
     */
    public HoldOutFilter(Collection<SmallTaxIdNode> heldOut, ProbFilter index, Predicate<SmallTaxIdNode> indexed) {
        this(heldOut, index == null ? null : new BloomChildIndex(index), null, indexed);
    }

    /**
     * Creates the filter with a k-mer index of FT of either kind, the Bloom filter or the bits.
     *
     * @param heldOut   the nodes of the genomes taken out
     * @param index     the k-mer index of FT, built on the database, or {@code null}
     * @param positions an unfiltered view of the store matched against, for the positions of the k-mers;
     *                  needed only if the index uses positions
     * @param indexed   whether the index has entries for k-mers stored at a node
     */
    public HoldOutFilter(Collection<SmallTaxIdNode> heldOut, ChildIndex index, KMerStore<SmallTaxIdNode> positions,
                         Predicate<SmallTaxIdNode> indexed) {
        Set<SmallTaxIdNode> set = Collections.newSetFromMap(new IdentityHashMap<>());
        set.addAll(heldOut);
        this.heldOut = set;
        ancestors = Collections.newSetFromMap(new IdentityHashMap<>());
        for (SmallTaxIdNode node : set) {
            for (SmallTaxIdNode a = node.getParent(); a != null; a = a.getParent()) {
                ancestors.add(a);
            }
        }
        heldSubtree = new IdentityHashMap<>();
        // Filled once here, for every child of an ancestor, so that lookups from several threads only read.
        for (SmallTaxIdNode a : ancestors) {
            SmallTaxIdNode[] children = a.getSubNodes();
            if (children != null) {
                for (SmallTaxIdNode child : children) {
                    isHeldSubtree(child);
                }
            }
        }
        this.index = index == null ? null : index.randomAccess(positions);
        this.positions = index != null && index.usesPositions() ? positions : null;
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

    // Whether every leaf at or below the node is held out.
    private boolean isHeldSubtree(SmallTaxIdNode node) {
        Boolean known = heldSubtree.get(node);
        if (known != null) {
            return known;
        }
        boolean res;
        if (heldOut.contains(node)) {
            res = true;
        } else if (!ancestors.contains(node)) {
            res = false;
        } else {
            res = true;
            for (SmallTaxIdNode child : node.getSubNodes()) {
                if (!isHeldSubtree(child)) {
                    res = false;
                    break;
                }
            }
        }
        heldSubtree.put(node, res);
        return res;
    }

    /**
     * Decides a hit: the node the k-mer counts at without the genomes taken out, or {@code null} if the
     * database would not hold it then.
     *
     * @param kmer the k-mer, in the form it is stored in
     * @param node the node it is stored at, {@code null} if it is not stored
     * @return the node, or {@code null}
     */
    @Override
    public SmallTaxIdNode accept(long kmer, SmallTaxIdNode node) {
        if (node == null || heldOut.contains(node)) {
            return null;
        }
        if (!ancestors.contains(node) || index == null || !indexed.test(node)) {
            return node;
        }
        long pos = -1;
        if (positions != null) {
            long[] posStore = new long[1];
            positions.getLong(kmer, posStore);
            pos = posStore[0];
        }
        SmallTaxIdNode[] children = node.getSubNodes();
        boolean held = false;
        SmallTaxIdNode other = null;
        int others = 0;
        for (int i = 0; i < children.length; i++) {
            SmallTaxIdNode child = children[i];
            if (carries(kmer, pos, i, child)) {
                if (heldSubtree.get(child)) {
                    held = true;
                } else {
                    others++;
                    other = child;
                }
            }
        }
        if (!held) {
            return node;
        }
        if (others == 0) {
            return null;
        }
        if (others == 1 && !carriesOther(kmer, pos, children.length)) {
            SmallTaxIdNode at = other;
            while (at.getSubNodes() != null && at.getSubNodes().length == 1) {
                at = at.getSubNodes()[0];
            }
            return at;
        }
        return node;
    }

    /**
     * Returns whether the index says that the subtree of a child carries a k-mer stored at its parent.
     *
     * @param kmer  the k-mer
     * @param pos   its position in the store, if the index uses positions
     * @param slot  the index of the child among the children of the parent
     * @param child the child
     * @return whether the index has the pair
     */
    protected boolean carries(long kmer, long pos, int slot, SmallTaxIdNode child) {
        return index.contains(kmer, pos, slot, child.getStoreIndex());
    }

    /**
     * Returns whether the index says that a genome sitting at the node of a k-mer, or one from outside its
     * subtree, carries it (the OTHER slot of the index).
     *
     * @param kmer the k-mer
     * @param pos  its position in the store, if the index uses positions
     * @param slot the slot after the children of the parent
     * @return whether the index has the pair
     */
    protected boolean carriesOther(long kmer, long pos, int slot) {
        return index.contains(kmer, pos, slot, AbstractKMerIndexGoal.OTHER_VALUE);
    }
}
